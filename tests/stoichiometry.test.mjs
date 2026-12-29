import {test} from 'node:test';
import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
import {amounts,worksheetCSV,importedRows} from '../chemflow/web/stoichiometry.js';
import {molecularSurface,proteinLayer} from '../chemflow/web/protein.js';
import {camera} from '../chemflow/web/pocket.js';

test('worksheet shares full precision numeric cases with native',()=>{
  const cases=JSON.parse(readFileSync(new URL('../examples/worksheet/units.json',import.meta.url),'utf8'));
  for(const {scale,row,expected} of cases){
    const actual=amounts(scale,row);
    assert.deepEqual(Object.keys(actual).sort(),Object.keys(expected).sort());
    for(const [key,x] of Object.entries(expected))assert.ok(Math.abs(actual[key]-x)<1e-12,key);
  }
});

const row={name:'=SUM(2,3)',equiv:'1.5',mw:'120',purity:'90',kind:'solid',role:'reactant'};
test('purity, density and stock molarity use separate conventions',()=>{
  assert.deepEqual(amounts('2',row),{mmol:3,mg:400});
  assert.deepEqual(amounts(2,{...row,kind:'liquid',density:0.8}),{mmol:3,mg:400,ml:.5});
  assert.deepEqual(amounts(2,{...row,kind:'stock',stock:2}),{mmol:3,ml:1.5});
  for(const change of [{kind:'stock',stock:0},{purity:101},{equiv:''},{mw:-1},{purity:0}])
    assert.ok(amounts(1,{...row,...change}).error);
  assert.ok(amounts(0,row).error);
});
test('product mass and assay-corrected yield, including zero recovery',()=>{
  const product={kind:'product',equiv:1,mw:200,isolated:160,purity:95};
  assert.deepEqual(amounts(1,product),{mmol:1,mg:200,yieldPct:76});
  assert.equal(amounts(1,{...product,isolated:'0'}).yieldPct,0);
  for(const isolated of ['1e-400','-1','1e500',' ','0x10'])assert.ok(amounts(1,{...product,isolated}).error);
  const csv=worksheetCSV({scale:1,rows:[{...product,review:true,record:2,isolated:100,purity:100}]});
  assert.match(csv,/Of planned theoretical mass/);
  assert.match(csv,/Check identity and stereo/);
  assert.match(csv,/"50"/);
  assert.doesNotMatch(csv,/Yield/);
  assert.equal(amounts(1,{...product,isolated:''}).yieldPct,undefined);
  assert.match(worksheetCSV({scale:1,rows:[{...product,isolated:250}]}),/above 100%/);
});
test('worksheet preserves missing ratios and provenance and quotes CSV',()=>{
  const rows=importedRows({sha256:'test-sha',rdkit:'version',steps:[{rows:[
    {...row,equiv:null},{...row,role:'product',equiv:1}
  ]}]},0);
  assert.equal(rows[0].equiv,'');
  assert.equal(rows[1].kind,'product');
  const csv=worksheetCSV({scale:'1',rows});
  assert.ok(csv.includes('"\'=SUM(2,3)"'));
  assert.match(csv,/test-sha/);
  assert.match(csv,/positive scale/);
});
test('probe envelope returns a closed mesh at the atom radius',()=>{
  const {vertices,faces}=molecularSurface([{point:[0,0,0],r:1.7}],.32);
  const counts=new Map();
  for(let i=0;i<faces.length;i++){
    const a=faces[i],b=faces[i%3===2?i-2:i+1];
    const key=Math.min(a,b)+'-'+Math.max(a,b);
    counts.set(key,(counts.get(key)||0)+1);
  }
  assert.ok(vertices.length>300);
  assert.ok([...counts.values()].every(n=>n===2));
  for(const {point,normal} of vertices){
    assert.ok(Math.abs(Math.hypot(...point)-1.7)<.1);
    assert.ok(point.reduce((v,c,k)=>v+c*normal[k],0)>1.5);
  }
});
test('surface mode uses shared triangles and no atom spheres',()=>{
  const atoms=[0,1.5].map(x=>({chain:'L',point:[x,0,0],r:1.7,symbol:'C'}));
  const layer=proteinLayer({atoms},[0,0,0],'L');
  const view=camera([[1,0,0],[0,1,0],[0,0,1]],[0,0,0],10,120,120);
  let triangles=0;
  const image={depth:new Float32Array(0),triangle(a,b,c){
    assert.equal(a.rgb.length,3);assert.ok(Number.isFinite(c.light));triangles++;
  }};
  layer(image,view,10,false,'surface',.85);
  assert.ok(triangles>100);
});
