"use strict";
// Force response reversal with no browser, requests or graphics runtime.
const assert = require("node:assert/strict");
const vm = require("node:vm");
const src = require("node:fs").readFileSync("chemflow/web/library.js", "utf8");
function node(tag, text) {
  return {tag, text, children: [],
    append(...kids) {for (const k of kids) {k.parentNode = this; this.children.push(k);}},
    replaceChildren(...kids) {this.children = []; this.append(...kids);}
  };
}
const panel = node("aside"), pending = [], errors = [], messages = [];
const a = {id:1, title:"A", tags:"", notes:"", saved:true, files:[], local:[], history:[]};
const b = {...a, id:2, title:"B"};
const ctx = {
  node, selected:null, renderer:0, items:[a,b], inspect(){}, render(){}, statusLine(text){messages.push(text)},
  $: () => panel, badge: () => node("span"), action:(text,click)=>({text,click}),
  closeView() {ctx.renderer++;}, fail:e=>errors.push(e), format:()=>"pdb",
  api:(method,body)=>new Promise(resolve=>pending.push({method,body,resolve})),
  refresh:async()=>{}
};
vm.runInNewContext(src.slice(src.indexOf("const drafts=new Map"),src.indexOf("function showTab("))+
  src.slice(src.indexOf("async function preview("),src.indexOf("let prior=")),ctx);
const notes = () => panel.children.find(x=>x.text==="Notes").children[0];
const save = () => panel.children.find(x=>x.text==="Save changes").click();
(async () => {
  ctx.details(a);
  const preview = ctx.preview(a,{name:"a.pdb",sha:"test"});
  notes().value="unsaved";
  notes().oninput();
  const saved = save();
  await save();
  assert.match(messages.at(-1),/progress/);
  assert.equal(pending.length,2);
  assert.equal(pending[1].body.notes,"unsaved");
  notes().value="newer";
  notes().oninput();
  ctx.details(b);
  pending[0].resolve({text:async()=>"invented"});
  pending[1].resolve({...a, notes:"unsaved"});
  await Promise.all([preview,saved]);
  assert.equal(ctx.selected.id,2);
  assert.equal(notes().value,"");
  assert.deepEqual(errors,[]);
  ctx.details(ctx.items[0]);
  assert.equal(notes().value,"newer");
  const retry = save();
  ctx.details(b);
  ctx.details(a);
  pending[2].resolve({...a, notes:"newer"});
  await retry;
  assert.equal(ctx.selected.notes,"newer");
  ctx.details({...a, notes:"later revision"});
  assert.equal(notes().value,"later revision");
  ctx.epoch=0;
  ctx.showTab=()=>{throw Error("Import stole focus")};
  panel.files=[{name:"invented.mol"}];
  vm.runInNewContext(src.slice(src.indexOf('$("files").onchange='),src.indexOf('$("settings").onclick=')),ctx);
  const imported=panel.onchange();
  ctx.details(b);
  pending[3].resolve(a);
  await imported;
  assert.equal(ctx.selected.id,2);
  assert.deepEqual(errors,[]);
  console.log("Stale preview, late edit/import, duplicate save and draft isolation passed.");
})().catch(e=>{ console.error(e); process.exitCode=1; });

// Exercise the same color callbacks as the embedded browser, without a web service.
{
  const fields = {
    style:{selectedIndex:1}, color:{selectedIndex:3}, customColor:{value:"#398a82"},
    colorCode:{value:"#gg1100",setAttribute(){},removeAttribute(){}}, codeError:{}, toneLabel:{},
    customTone:{}, resetTone:{}, chains:{querySelectorAll:()=>[{value:"B"}],querySelector:()=>true},
  };
  const calls=[];
  const page = {
    $:id=>fields[id], volume:null, $3Dmol:{SurfaceType:{VDW:"VDW"}},
    viewer:{removeAllSurfaces(){}, removeAllShapes(){}, render(){},
      setStyle:(...args)=>calls.push(args),addStyle:(...args)=>calls.push(args),addSurface:(...args)=>calls.push(args)}
  };
  vm.runInNewContext(src.slice(src.indexOf("function showTone("),src.indexOf("async function preview(")),page);
  page.applyTone();
  assert.equal(fields.codeError.hidden,false);
  assert.equal(fields.customColor.value,"#398a82");
  assert.equal(calls.length,0);
  fields.colorCode.value="000000";page.applyTone();
  assert.equal(fields.codeError.hidden,true);
  assert.equal(fields.toneLabel.textContent,"Carbon");
  assert.equal(fields.resetTone.hidden,false);
  assert.equal(calls.at(-2)[1].stick.colorscheme,"Jmol");
  assert.equal(calls.at(-1)[0].chain.join(""),"B");
  assert.equal(calls.at(-1)[0].elem,"C");
  assert.equal(calls.at(-1)[1].sphere.color,0);
  fields.style.selectedIndex=0;
  fields.colorCode.value="#00ffa0";page.applyTone();
  assert.equal(calls.at(-2)[1].cartoon.color,0x00ffa0);
  assert.equal(calls.at(-1)[1].stick.colorscheme,"Jmol");
  fields.style.selectedIndex=2;page.draw();
  assert.equal(calls.at(-1)[1].color,0x00ffa0);
  assert.equal(calls.at(-1)[1].opacity,.87);
  fields.color.selectedIndex=0;page.showTone();page.draw();
  assert.equal(fields.customTone.hidden,true);
  assert.equal(fields.resetTone.hidden,true);
  assert.equal(calls.at(-1)[1].colorscheme,"chain");
  assert.equal(calls.at(-1)[1].color,undefined);
  console.log("Structure Library swatch, hex validation, layer scope and reset passed.");
}
