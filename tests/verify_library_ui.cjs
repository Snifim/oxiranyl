/** Optional browser layout test. Intercepts all requests and uses only synthetic records. */
const { chromium } = require("playwright");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const rows = ["Sample A", "Sample B", "Sample C"].map((title,i)=>({
 title,accession:"SYN0"+(i+1),id:"demo"+i,kind:"Structure",source:"Import",saved:true,
 favorite:!i,files:[],history:[],method:"Synthetic",local:[{name:"sample.mol",bytes:340,sha:"a".repeat(64)}]
}));
(async()=>{
 const browser=await chromium.launch({headless:true,channel:process.env.BROWSER_CHANNEL||"chrome"});
 try {
  for(const [width,height,appearance] of [[1360,830,"dark"],[840,540,"light"],[620,680,"dark"]]){
   const page=await browser.newPage({viewport:{width,height},colorScheme:appearance});
   const errors=[];
   page.on("pageerror",e=>errors.push(e.message));
   let prefs={cards:"false",appearance:"system"};
   const snap=async name=>{
    if(process.argv[2])await page.screenshot({path:path.join(process.argv[2],width+"-"+name+".png")});
    assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth),false)
   };
   await page.route("**/*",route=>{
    const url=new URL(route.request().url());
    assert.equal(url.hostname,"library.invalid");
    const key=url.pathname.split("/").at(-1);
    if(!key||["library.js","library.css"].includes(key))
     return route.fulfill({path:path.resolve("chemflow/web",key||"library.html")});
    if(key==="3Dmol-min.js")return route.fulfill({body:"",contentType:"text/javascript"});
    if(key==="prefs")prefs={...prefs,...route.request().postDataJSON()};
    const responses={list:{rows,prefs},prefs,jobs:[],search:{rows:[]}};
    assert.ok(Object.hasOwn(responses,key),key);return route.fulfill({json:responses[key]});
   });
   await page.goto("https://library.invalid/library/");
   page.setDefaultTimeout(3000);
   await page.locator("#recentList button").first().waitFor();
   const centers=await page.evaluate(()=>["searchbar","query","go","magnifier"].map(id=>{
    const r=document.getElementById(id).getBoundingClientRect();return r.y+r.height/2
   }));
   assert.ok(Math.max(...centers)-Math.min(...centers)<=1);
   const hints=await page.evaluate(()=>[...document.querySelectorAll("input[placeholder]")].map(input=>{
    const hint=getComputedStyle(input,"::placeholder");
    return [hint.color, getComputedStyle(input).color, hint.opacity];
   }));
   assert.ok(hints.length>=3);
   for(const [gray,ink,opacity] of hints){
    assert.equal(gray,appearance==="dark"?"rgb(162, 162, 162)":"rgb(105, 105, 105)");
    assert.notEqual(gray,ink);
    assert.equal(opacity,"1");
   }
   await snap("home");
   if(width<=760)await page.click("#toggleSide");
   await page.getByRole("button",{name:/My Library/}).click();
   await page.fill("#query","Sample B");
   assert.equal(await page.locator("#results tbody tr").count(),1);
   await page.click("#results tr[tabindex]");
   await page.locator("#detail h2").waitFor();
   assert.equal(await page.locator("#detail h2").textContent(),"Sample B");
   assert.equal(await page.evaluate(()=>document.querySelector("#results").scrollWidth>document.querySelector("#results").clientWidth+1),false);
   await snap("detail");
   await page.click("#toggleDetail");
   await page.click("#cards");
   await page.locator(".card").waitFor();
   await page.fill("#query","");
   assert.equal(await page.locator(".card").count(),3);
   await page.check("#offline");
   await page.click("#tableView");
   await page.locator("#results tbody").waitFor();
   if(!await page.isVisible("#side"))await page.click("#toggleSide");
   await page.click("#filters summary");
   await page.fill("#org","Missing");
   assert.equal(await page.locator("#results .empty").count(),1);
   await page.click("#clear");
   assert.equal(await page.locator("#results tbody tr").count(),3);
   assert.deepEqual(errors,[]);
   console.log("Offline UI passed",width,appearance);
   await page.close();
  }
 } finally {await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
