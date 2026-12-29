"use strict";
// Actual search dispatcher in a local DOM stub. No HTTP, files or external data.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const vm = require("node:vm");
const html = fs.readFileSync("chemflow/web/library.html", "utf8");
const source = fs.readFileSync("chemflow/web/library.js", "utf8");
assert.match(html, /<input[^>]*id="offline"[^>]* checked/);
assert.match(html, /<form method="dialog"><button value="cancel" autofocus>/);
assert.match(source, /form\[role=search\]/);
const calls = [];
const fields = {
  go:{}, messages:{}, source:{value:"All sources"}, query:{value:"1ABC"},
  offline:{checked:true}, lookupText:{}, lookup:{
    addEventListener(event, handle, options){
      assert.equal(event, "close");
      assert.equal(options.once, true);
      this.finish = value => { this.open=false; this.returnValue=value; handle(); };
    },
    showModal(){assert.ok(!this.open); this.open=true;}
  }
};
const context = {
  $: id => fields[id], tab:0, epoch:0, details(){}, closeView(){}, render(){},
  api: async (op, args) => { assert.equal(op, "search"); calls.push(args); return {rows:[]}; }
};
vm.runInNewContext(source.slice(source.indexOf("const localTab="),source.indexOf("function matches(x)")),context);
(async()=>{
  await context.search();
  assert.equal(calls.length,1);
  assert.equal(calls.pop().offline,true);
  fields.offline.checked=false;
  for(const change of ["cancel","key","recipient","offline","other tab","allow"]){
    const pending=context.search();
    assert.equal(fields.lookup.open,true);
    assert.equal(fields.lookupText.textContent,"Send “1ABC” to RCSB?");
    await context.search(); // a repeated keystroke cannot bypass the modal
    assert.equal(calls.length,0);
    if(change==="key")fields.query.value="different";
    if(change==="recipient")fields.source.value="PubChem";
    if(change==="offline")fields.offline.checked=true;
    if(change==="other tab")context.tab=1;
    fields.lookup.finish(change==="cancel"?"cancel":"send");
    await pending;
    assert.equal(calls.length,change==="allow"?1:0);
    fields.query.value="1ABC"; fields.source.value="All sources"; fields.offline.checked=false; context.tab=0;
  }
  assert.equal(calls[0].source,"RCSB");
  assert.equal(calls[0].q,"1ABC");
  assert.equal(calls[0].offline,false);
  context.tab=1;
  await context.search();
  assert.equal(calls.length,1);
  console.log("Offline default, public confirmation, stale input, cancellation and local-only paths passed");
})().catch(error=>{console.error(error);process.exitCode=1;});
