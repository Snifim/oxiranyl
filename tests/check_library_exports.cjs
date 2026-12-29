"use strict";
// Evaluate the actual standalone export routines without loading a browser or library.
const fs = require("node:fs");
const vm = require("node:vm");
const assert = require("node:assert/strict");
const src = fs.readFileSync("chemflow/web/library.js", "utf8");
let result;
const ctx = {blob: (body, mime, filename) => { result = {body, mime, filename}; }};
vm.runInNewContext(src.slice(src.indexOf("function shareMetadata("), src.indexOf("async function edit(")), ctx);
const sentinel = "LOCAL_SENTINEL";
const local = {source:"Import", title:sentinel+".pdb", accession:sentinel, tags:sentinel, notes:sentinel,
    local:[{name:sentinel,path:"/"+sentinel,sha:sentinel}],history:[{name:sentinel}],id:sentinel,collection:sentinel};
for (const csv of [true,false]) {
    for (const source of ["Import","Other"]) {
        ctx.metadata({...local, source},csv);
        assert.ok(!JSON.stringify(result).includes(sentinel));
        if (!csv) assert.deepEqual(JSON.parse(result.body), {source:"Import",kind:"Local file",fileCount:1});
    }
    for (const source of ["RCSB","EMDB","Zenodo","PubChem","AlphaFold"]) {
        const record = {...local,source,accession:"DEMO", title:'  =A1+"two"',authors:{path:sentinel},doi:"10.demo"};
        ctx.metadata(record,csv);
        assert.ok(!JSON.stringify(result).includes(sentinel));
        assert.ok(result.body.includes("DEMO"));
        if (csv) assert.ok(result.body.includes("'  =A1+"));
        else assert.equal(JSON.parse(result.body).title,record.title);
    }
    ctx.metadata(local,csv,true);
    assert.ok(result.body.includes(sentinel));
    assert.ok(!result.filename.includes(sentinel));
}
// Exercise the actual details-panel callbacks with an in-memory DOM substitute.
function node(tag,text){
    return {tag,text,children:[],
        append(...nodes){for(const child of nodes){child.parentNode=this;this.children.push(child);}},
        replaceChildren(...nodes){this.children=[];this.append(...nodes);}
    };
}
const panel=node("section");
Object.assign(ctx,{node,selected:null,selectionVersion:0,drafts:new Map(),closeView(){},inspect:()=>{},$:()=>panel,badge:text=>node("badge",text),
    bytes:()=>"bytes",action:(text,click)=>({...node("button",text),click})});
vm.runInNewContext(src.slice(src.indexOf("function details("),src.indexOf("function showTab(")),ctx);
ctx.details({...local,files:[],history:[{stamp:"2000-01-01",action:sentinel,name:sentinel}]});
const full=panel.children.find(child=>child.tag==="details");
assert.ok(full.children.some(child=>child.tag==="summary"&&child.text.includes("local use")));
for(const label of ["JSON","CSV"]){
    result=null;
    panel.children.find(child=>child.text===label).click();
    assert.ok(result && !JSON.stringify(result).includes(sentinel));
    full.children.find(child=>child.text==="Full "+label).click();
    assert.ok(result.body.includes(sentinel));
}
console.log("Passed detail actions, local, unknown, public, full export and CSV formula checks.");
