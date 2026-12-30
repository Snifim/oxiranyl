"use strict";
const $=id=>document.getElementById(id);
const node=(tag,text,cls)=>{const el=document.createElement(tag);if(text!=null)el.textContent=text;if(cls)el.className=cls;return el};
const put=(id,...nodes)=>$(id).replaceChildren(...nodes);
const statusLine=text=>$("status").textContent=text;
const fail=e=>statusLine(e.message||String(e));
const action=(text,fn,cls)=>{const b=node("button",text,cls);b.onclick=e=>{e.stopPropagation();Promise.resolve().then(fn).catch(fail)};return b};
const link=(text,url)=>{const a=node("a",text,"link");a.href=url;a.target="_blank";a.rel="noopener noreferrer";return a};
const badge=text=>node("span",text,"tag");
const bytes=n=>n>=1048576?(n/1048576).toFixed(1)+" MiB":(n/1024).toFixed(1)+" KiB";
const format=name=>name.toLowerCase().replace(/\.gz$/,"").split(".").pop();
const tabs=["Discover","My Library","Cryo-EM Maps","Published Datasets","Downloads","Favorites"];
const sources=["RCSB","EMDB","Zenodo","PubChem","AlphaFold"];
let tab=0,collection="",items=[],saved=[],prefs={},selected,page=1,query="",sort="source",dir=1,epoch=0;
let next=false,viewer,volume,renderer=0,initialView;
// Simple local line icons follow the text color in both appearances.
const glyphs={
 side:"M3 4h18v16H3z M9 4v16",
 detail:"M3 4h18v16H3z M15 4v16",
 search:"M17 10a7 7 0 1 1-14 0a7 7 0 1 1 14 0M15 15l6 6",
 library:"M3 5h5l2 3h11v12H3z",
 maps:"M2 8l10-5 10 5-10 5z M2 12l10 5 10-5 M2 16l10 5 10-5",
 paper:"M5 2h9l5 5v15H5z M14 2v6h5 M8 12h8 M8 16h6",
 downloads:"M12 3v12m-5-5 5 5 5-5 M4 15v5h16v-5",
 star:"M12 2l3 7h7l-5.5 5 2 7-6.5-4-6.5 4 2-7L2 9h7z",
 molecule:"M12 2l9 5v10l-9 5-9-5V7z M7 9v6 M12 18l5-3 M12 6l5 3",
 protein:"M3 8C4 1 13 5 12 10S3 20 7 21s10-7 9-12-7-6-9 1 11 12 14 4"
};
function icon(name){
 const ns="http://www.w3.org/2000/svg",svg=document.createElementNS(ns,"svg"),path=document.createElementNS(ns,"path");
 svg.setAttribute("viewBox","0 0 24 24");svg.setAttribute("aria-hidden","true");
 path.setAttribute("d",glyphs[name]);path.setAttribute("stroke","currentColor");path.setAttribute("fill","none");
 path.setAttribute("stroke-width","1.6");path.setAttribute("stroke-linejoin","round");path.setAttribute("stroke-linecap","round");
 svg.append(path);return svg
}
const main=document.querySelector("main");
function panels(side,inspector){
 main.classList.toggle("no-side",!side);main.classList.toggle("inspect",inspector);
 for(const [id,on] of [["toggleSide",side],["toggleDetail",inspector]]){
  $(id).classList.toggle("on",on);$(id).setAttribute("aria-expanded",String(on));
 }
 requestAnimationFrame(()=>{if(viewer){viewer.resize();viewer.render()}})
}
function inspect(show){
 panels(!main.classList.contains("no-side")&&(!show||innerWidth>1020),show)
}
function counts(){
 const nav=document.querySelectorAll("nav button");
 for(const [index,n] of [[1,saved.length],[5,saved.filter(x=>x.favorite).length]]){
  const badge=nav[index]?.querySelector("span");if(badge)badge.textContent=n||""
 }
}
function browse(x){
 showTab(1);$("query").value=x.accession;details(x);render()
}
function layout(data){
 const local=localTab(),home=!local&&!query;
 $("discovery").classList.toggle("home",home);
 $("heading").textContent=collection||tabs[tab];
 $("query").placeholder=local?"Search names, accessions, notes or tags":"Name, organism, keyword, DOI or accession…";
 $("guidance").textContent=home?($("offline").checked?"Search cached records or open files from My Library.":tab===2?"Search public density maps in EMDB.":tab===3?"Explore published files and datasets on Zenodo.":"Search public structures, compounds, maps and datasets."):"";
 $("keyhint").hidden=local;
 $("go").hidden=local;
 $("resultBar").hidden=home;
 $("total").textContent=data.length+(data.length===1?" record":" records");
 $("filterCount").textContent=["res","org","mass","date","method","format"].filter(id=>$(id).value).length||"";
 $("tableView").setAttribute("aria-pressed",String(String(prefs.cards).toLowerCase()!=="true"));
 $("cards").setAttribute("aria-pressed",String(String(prefs.cards).toLowerCase()==="true"));
 $("recent").hidden=tab!==0||!saved.length;
 if(home&&tab===0){
  const recent=saved.slice().sort((a,b)=>String(b.history.at(-1)?.stamp||"").localeCompare(a.history.at(-1)?.stamp||"")).slice(0,3);
  put("recentList",...recent.map(x=>{
   const b=action("",()=>browse(x));b.append(icon("library"),node("strong",x.title),node("small",x.source+" · "+x.accession));return b
  }))
 }
 counts()
}
function clearFilters(){
 for(const key of ["res","org","mass","method","date","format"])$(key).value="";
 if(!$("source").disabled)$("source").value="All sources";
 render()
}
function emptyResults(){
 const box=node("div",null,"empty");
 if(localTab()&&!saved.length){
  box.append(node("h2","Your library is empty"),node("p","Import a local file or save a record from Discover."),action("Import Files…",()=>$("files").click(),"primary"))
 }else if(tab===5&&!saved.some(x=>x.favorite)){
  box.append(node("h2","No favorites yet"),node("p","Mark a record as a favorite to find it here."),action("Open My Library",()=>showTab(1)))
 }else{
  box.append(node("h2","No matching records"),node("p","Try another search or clear the current filters."));
  if($("filterCount").textContent||(!$("source").disabled&&$("source").value!=="All sources"))box.append(action("Clear filters",clearFilters))
 }
 put("results",box)
}

const systemDark=window.matchMedia("(prefers-color-scheme: dark)");
function applyAppearance(mode){
 $("appearance").value=mode;
 window.webkit?.messageHandlers?.appearance?.postMessage(mode);
 const dark=mode==="dark"||(mode==="system"&&systemDark.matches);
 document.documentElement.dataset.theme=dark?"dark":"light";
 if(viewer){viewer.setBackgroundColor(sceneBackground());viewer.render()}
}
const sceneBackground=()=>getComputedStyle(document.documentElement).getPropertyValue("--scene").trim();
window.addEventListener("unhandledrejection",e=>fail(e.reason));

async function api(path,data={},binary=false,upload=false){
 const r=await fetch(path,{method:"POST",headers:{"X-Oxiranyl":"library",...(upload?{"X-Name":encodeURIComponent(data.name)}:{})},body:upload?data:JSON.stringify(data)});
 if(!r.ok)throw Error(await r.text()||"Local library unavailable");
 return binary?r:r.json();
}
async function refresh(){
 ({rows:saved,prefs}=await api("list"));
 const groups=[...new Set(saved.map(x=>x.collection).filter(Boolean))].sort();
 put("collections",...groups.map(g=>action(g,()=>showTab(1,g),g===collection?"on":"")));
 if(!groups.length)put("collections",node("small","Assign a collection in record details."));
 items=items.map(x=>saved.find(y=>y.id===x.id)||x);
}
async function prefer(key,val){prefs=await api("prefs",{[key]:val})}
function download(url,name){
 const a=node("a");a.href=url;a.download=name;document.body.append(a);a.click();a.remove();
}
function blob(data,type,name){
 const url=URL.createObjectURL(new Blob([data],{type}));download(url,name);setTimeout(()=>URL.revokeObjectURL(url),60000)
}
function shareMetadata(x){
 if(!["RCSB","EMDB","Zenodo","PubChem","AlphaFold"].includes(x.source)){
  // Imported titles are filenames and accessions are content hashes.
  return {source:"Import",kind:"Local file",fileCount:Array.isArray(x.local)?x.local.length:0};
 }
 const fields=["source","accession","kind","title","method","resolution","mass","organism",
               "date","version","authors","publication","doi"];
 return Object.fromEntries(fields.filter(k=>["string","number"].includes(typeof x[k])).map(k=>[k,x[k]]));
}
function metadata(record,csv,full=false){
 const x=full?record:shareMetadata(record);
 const name=full?"Oxiranyl-full-record":x.source==="Import"?"Oxiranyl-local-summary":
  x.source+"-"+String(x.accession||"record").replace(/[^A-Za-z0-9_-]/g,"_");
 if(!csv)return blob(JSON.stringify(x,null,2),"application/json",name+".json");
 const cell=v=>{
  let s=typeof v==="object"?JSON.stringify(v):String(v);
  if(/^\s*[=+@\-]|^[\t\r\n]/.test(s))s="'"+s;
  return '"'+s.replaceAll('"','""')+'"'
 };
 blob([Object.keys(x),Object.values(x)].map(row=>row.map(cell).join(",")).join("\r\n"),"text/csv",name+".csv");
}
const drafts=new Map(), saving=new Set();
let selectionVersion=0;
async function edit(x,fields){
 if(saving.has(x.id)){
  statusLine("Save in progress. Newer edits are still drafts.");
  return;
 }
 saving.add(x.id);
 const draft=drafts.get(x.id);
 try{
  const value=await api("edit",{id:x.id,...fields});
  items=items.map(r=>r.id===x.id?value:r);
  if(draft && Object.keys(draft).every(k=>fields[k]===draft[k]) && draft===drafts.get(x.id))drafts.delete(x.id);
  // A return to the same record must also refresh full-record exports.
  if(selected?.id===x.id)details(value);
  await refresh();
  render();
  if(selected?.id===x.id)statusLine(drafts.has(x.id)?"Earlier changes saved. Save again for newer edits.":"Catalog updated");
 }finally{saving.delete(x.id)}
}
function details(x){
 if(selected?.id!==x?.id){
  selectionVersion++;
  if(selected)closeView();
 }
 selected=x;inspect(!!x);
 $("detail").scrollTop=0;
 if(!x){put("detail",node("h2","Record details"),node("p","Choose a result to inspect its source, preview a file or save it to your library."));return}
 const panel=$("detail");panel.replaceChildren(badge(x.source),badge(x.kind),node("h2",x.title),node("p",x.accession));
 const fields={};
 for(const [k,label] of [["collection","Collection"],["tags","Tags"],["notes","Notes"]]){
  const l=node("label",label),input=node(k==="notes"?"textarea":"input");input.value=drafts.get(x.id)?.[k]??x[k]??"";input.maxLength=8000;l.append(input);fields[k]=input
 }
 const values=()=>Object.fromEntries(Object.entries(fields).map(([k,e])=>[k,e.value]));
 for(const input of Object.values(fields))input.oninput=()=>drafts.set(x.id,values());
 panel.append(action(x.saved?"Save changes":"Save record",()=>edit(x,values()),"primary"),
 action(x.favorite?"★ Favorite":"☆ Favorite",()=>edit(x,{...values(),favorite:!x.favorite})));
 if(x.saved)panel.append(action("Archive",()=>edit(x,{...values(),saved:false})));
 panel.append(node("h3","Files"));
 const local=(f)=>{const box=node("div",null,"file");box.append(node("b",f.name),node("p",bytes(f.bytes)+" · Saved"),
 action("View",()=>preview(x,f)),action("Reveal",()=>api("reveal",{id:x.id,sha:f.sha})),
 action("Export",()=>download("export/"+x.id+"/"+f.sha,f.name)));
 const meta=node("details");meta.append(node("summary","File location and checksum"),node("p","SHA-256 "+f.sha),node("small",f.path));box.append(meta);panel.append(box)};
 x.local.forEach(local);
 x.files.forEach((f,i)=>{
  if(x.local.some(y=>y.url===f.url))return;
  const box=node("div",null,"file");box.append(node("b",f.name),node("p",f.name.toLowerCase().includes(".pdbqt")?"Published prepared file":f.conditional?"Legacy format · availability varies":f.size?bytes(f.size):"Remote file"));
  box.append(action("Preview",()=>preview(x,f,i)),action("Download",async()=>{
   if($("offline").checked)throw Error("Offline mode is active.");
   await api("queue",{id:x.id,index:i});statusLine("Added to download queue");await poll()
  }));panel.append(box)
 });
 if(!x.files.length&&!x.local.length)panel.append(node("p","No supported standalone file listed. See the original record."));
 panel.append(node("h3","Provenance"));
 const dl=node("dl");
 for(const [k,v] of Object.entries({"Method":x.method,"Resolution":x.resolution&&x.resolution+" Å","Organism":x.organism,"Mass":x.mass&&x.mass+" kDa","Publication / release":x.date,"Version":x.version,"Authors":x.authors,"Publication":x.publication,"DOI":x.doi,"EMDB":x.emdb?.join(", "),"Related":x.related?.join(", "),"Abstract":x.abstract})){
  if(v)dl.append(node("dt",k),node("dd",v))
 }
 panel.append(dl);
 if(x.link)panel.append(link("Original entry",x.link));
 if(x.doi)panel.append(link("Publication","https://doi.org/"+x.doi));
 for(const [label,text] of [[x.source==="Import"?"Copy file hash":"Copy accession",x.accession],[x.source==="Import"?"Copy filename and hash":"Copy citation",[x.authors,x.publication||x.title,x.date,x.doi||x.link,x.source+" "+x.accession].filter(Boolean).join(". ")]]){
  panel.append(action(label,async()=>{await navigator.clipboard.writeText(text);statusLine("Copied")}))
 }
 panel.append(node("h3","Export summary"),node("small",x.source==="Import"?
  "Local imports include only the record type and file count.":
  "Public reference fields only. Excludes local paths, tags, notes and history."),
  action("JSON",()=>metadata(x,false)),action("CSV",()=>metadata(x,true)));
 const full=node("details");
 full.append(node("summary","Full record for local use"),node("p","Includes identifiers, file locations, saved notes and history. Check before sharing."),
  action("Full JSON",()=>metadata(x,false,true)),action("Full CSV",()=>metadata(x,true,true)));
 panel.append(full,...Object.values(fields).map(f=>f.parentNode));
 panel.append(node("h3","History"));
 for(const event of x.history)panel.append(node("p",event.stamp.slice(0,19).replace("T"," ")+" UTC · "+event.action+" · "+event.name))
}
function showTab(i,g=""){
 epoch++;tab=i;collection=g;page=1;items=[];query="";next=false;
 $("query").value="";$("messages").textContent="";$("go").disabled=false;
 for(const b of $("examples").children)b.hidden=(i===2&&b.dataset.source!=="EMDB")||(i===3&&b.dataset.source!=="Zenodo");
 $("heading").textContent=g||tabs[i];$("downloads").hidden=i!==4;
 $("discovery").hidden=i===4;closeView();details();
 $("source").disabled=i===2||i===3;
 $("source").value=i===2?"EMDB":i===3?"Zenodo":"All sources";
 document.querySelectorAll("nav button").forEach((b,j)=>{
  b.classList.toggle("on",!g&&i===j); b.setAttribute("aria-current",!g&&i===j?"page":"false");
 });
 $("content").scrollTop=0;
 if(innerWidth<=760)panels(false,false);
 render();refresh().then(render)
}
const localTab=()=>tab===1||tab===5;
function scope(q){
 const source=$("source").value;
 if(source!=="All sources")return [source];
 if(/^emd[-_ ]/i.test(q))return ["EMDB"];
 if(/^(pdb:|pdb_)|^\d(?=.*[a-z])[a-z\d]{3}$/i.test(q))return ["RCSB"];
 if(/^AF-|^[a-z]\d[a-z0-9]{3}\d$/i.test(q))return ["AlphaFold"];
 if(/^10\./.test(q))return ["Zenodo","RCSB","EMDB"];
 return ["RCSB","EMDB","Zenodo","PubChem"];
}
async function search(p=1){
 if($("lookup").open)return;
 const id=++epoch;
 query=$("query").value.trim();page=p;next=false;items=[];details();closeView();
 if(localTab()||!query){$("messages").textContent="";$("go").disabled=false;return render()}
 $("go").disabled=true;$("messages").textContent="Searching public records…";render();
 const notes=[];
 const destinations=scope(query), offline=$("offline").checked;
 if(!offline){
  const dialog=$("lookup");
  dialog.returnValue="cancel";
  $("lookupText").textContent="Send “"+query+"” to "+destinations.join(", ")+"?";
  await new Promise(resolve=>{dialog.addEventListener("close",resolve,{once:true});dialog.showModal()});
  if(id!==epoch)return;
  if(dialog.returnValue!=="send"||$("offline").checked||$("query").value.trim()!==query||
     localTab()||JSON.stringify(scope(query))!==JSON.stringify(destinations)){
   $("messages").textContent="Search cancelled.";$("go").disabled=false;return;
  }
 }
 await Promise.all(destinations.map(async source=>{
  try{
   if(source==="Import")throw Error("Open My Library for imported files.");
   const r=await api("search",{source,q:query,page,offline});
   if(id!==epoch)return;
   items.push(...r.rows);next ||= r.rows.length>=6;
   if(r.notice)notes.push(source+" · "+r.notice);
   render()
  }catch(e){notes.push(source+" · "+e.message)}
 }));
 if(id!==epoch)return;
 $("go").disabled=false;
 $("messages").textContent=notes.join("\n");render();
}
function matches(x){
 const method=$("method").value,fmt=$("format").value;
 const text=[x.title,x.organism,x.accession,x.doi,x.tags,x.notes,x.authors,x.publication,x.collection].join(" ").toLowerCase();
 return (!collection||x.collection===collection)&&(!localTab()||text.includes($("query").value.toLowerCase()))&&
 (tab!==5||x.favorite)&&($("source").value==="All sources"||x.source===$("source").value)&&
 (!method||(method==="cryo"?/cryo[ -]?(?:electron|em)/i.test(x.title+" "+x.method):(x.method||"").toLowerCase().includes(method)))&&
 (!$("res").value||x.resolution>0&&x.resolution<=+$("res").value)&&
 (!$("mass").value||x.mass>0&&x.mass<=+$("mass").value)&&
 (x.organism||"").toLowerCase().includes($("org").value.toLowerCase())&&
 (!$("date").value||x.date>=$("date").value)&&
 (!fmt||[...x.files,...x.local].some(f=>format(f.name)===fmt||f.name.toLowerCase().endsWith("."+fmt)))
}
let thumbnails=new IntersectionObserver(events=>events.forEach(async e=>{
 if(!e.isIntersecting)return;
 thumbnails.unobserve(e.target);
 if($("offline").checked)return;
 try{const r=await api("thumbnail",{id:e.target.dataset.id},true);e.target.src=URL.createObjectURL(await r.blob())}
 catch{e.target.remove()}
}));
function render(){
 const data=(localTab()?saved:items).filter(matches).sort((a,b)=>String(a[sort]??"").localeCompare(String(b[sort]??""),undefined,{numeric:true})*dir);
 layout(data);
 const cards=String(prefs.cards).toLowerCase()==="true";$("cards").classList.toggle("on",cards);$("tableView").classList.toggle("on",!cards);
 $("suggestions").hidden=localTab()||!!query;
 $("pages").hidden=localTab()||!query;$("prev").disabled=page===1;$("next").disabled=!next;
 $("page").textContent="Page "+page+" · "+data.length+" shown";
 thumbnails.disconnect();for(const img of $("results").querySelectorAll("img"))URL.revokeObjectURL(img.src);
 put("results");if(!$("suggestions").hidden)return;
 if(!data.length){if(!$("go").disabled)emptyResults();return}
 const wrap=node(cards?"div":"table",null,cards?"cards":""),body=node("tbody");
 if(!cards){
  const header=node("tr");
  for(const [title,key] of [["Source","source"],["Record","title"],["Å","resolution"],["Method","method"],["Date","date"],["Organism","organism"],["Authors","authors"],["Publication","publication"]]){
   const th=node("th");
   th.append(action(title+(sort===key?(dir===1?" ↑":" ↓"):""),()=>{dir=sort===key?-dir:1;sort=key;render()}));
   if(sort===key)th.setAttribute("aria-sort",dir===1?"ascending":"descending");
   header.append(th)
  }
  wrap.append(node("thead"),body);wrap.firstChild.append(header)
 }
 for(const x of data){
  const r=node(cards?"article":"tr",null,cards?"card":"");r.tabIndex=0;r.classList.toggle("selected",selected?.id===x.id);
  const choose=()=>{details(x);for(const e of wrap.querySelectorAll(".selected"))e.classList.remove("selected");r.classList.add("selected")};
  r.onclick=choose;r.onkeydown=e=>{if(e.key==="Enter")choose()};
  r.oncontextmenu=e=>{
   e.preventDefault();choose();const menu=$("context");
   const option=(label,fn)=>action(label,()=>{menu.hidden=true;return fn()});
   put("context",option(x.favorite?"Remove favorite":"Add favorite",()=>edit(x,{favorite:!x.favorite})),
     option(x.source==="Import"?"Copy file hash":"Copy accession",()=>navigator.clipboard.writeText(x.accession)),option("Export summary JSON",()=>metadata(x,false)));
   menu.style.left=Math.max(0,Math.min(innerWidth-176,e.clientX))+"px";
   menu.style.top=Math.max(0,Math.min(innerHeight-148,e.clientY))+"px";menu.hidden=false
  };
  const dest=cards?r:node("td");
  if(cards&&x.thumbnail&&!$("offline").checked){const img=node("img");img.alt=x.accession;img.dataset.id=x.id;r.append(img);thumbnails.observe(img)}
  const tag=badge(x.source);if(cards)r.append(tag);else{const td=node("td");td.append(tag);r.append(td)}
  const fmts=new Set([...x.files,...x.local].map(f=>f.name.split(".").slice(1).join(".")));
  dest.append(node("small",(x.favorite?"★ ":"")+x.accession),node("strong",x.title),node("small",[x.local.length?"On disk":x.saved?"Saved":"Online",...fmts].join(" · ")));
  if(!cards)r.append(dest);
  const cells=[x.resolution?(cards?x.resolution+" Å":x.resolution):"—",x.method||x.kind,x.date,x.organism,x.authors,x.publication];
  if(cards)r.append(node("p",cells.slice(0,4).filter(Boolean).join(" · ")));
  else for(const v of cells){const td=node("td",String(v||"—").slice(0,85));td.title=v||"";r.append(td)}
  (cards?wrap:body).append(r)
 }
 put("results",wrap)
}
function closeView(){
 renderer++;if(viewer){viewer.destroy();viewer=null} $("viewer").hidden=true;$("viewer").classList.remove("big");$("full").textContent="Expand";
 $("discovery").hidden=tab===4;

 volume=null
}
function showTone(){
 $("customTone").hidden=$("color").selectedIndex!==3;
 $("resetTone").hidden=$("color").selectedIndex===0;
 $("toneLabel").textContent=["Cartoon","Carbon","Surface"][$("style").selectedIndex];
 $("colorCode").value=$("customColor").value.toUpperCase();
 $("colorCode").removeAttribute("aria-invalid");
 $("codeError").hidden=true
}
function applyTone(){
 const code=$("colorCode").value.trim().replace(/^#/,"");
 if(!/^[0-9a-f]{6}$/i.test(code)){
  $("colorCode").setAttribute("aria-invalid","true");$("codeError").hidden=false;return
 }
 $("customColor").value="#"+code;showTone();draw()
}
function draw(){
 if(!viewer)return;
 viewer.removeAllSurfaces();viewer.removeAllShapes();
 if(volume){
  const iso=Number($("level").value);$("value").value=iso.toPrecision(4);
  viewer.addIsosurface(volume,{isoval:iso,color:"#358abe",opacity:0.86,smoothness:1});
 }else{
  const chains=[...$("chains").querySelectorAll("input:checked")].map(c=>c.value);
  const filter=$("chains").querySelector("input")?{chain:chains}:{};
  const custom=$("color").selectedIndex===3;
  const scheme=["chain","ssPyMol","Jmol","Jmol"][$("color").selectedIndex];
  const paint=custom?{color:parseInt($("customColor").value.slice(1),16)}:{colorscheme:scheme};
  viewer.setStyle({},{});
  if(!$("chains").querySelector("input")||chains.length){
   const shape=$("style").selectedIndex;
   if(shape===0){
    viewer.setStyle(filter,{cartoon:paint});
    viewer.addStyle({...filter,hetflag:true},{stick:{radius:.18,colorscheme:"Jmol"}})
   }else if(shape===1){
    const sticks=style=>({stick:{radius:.15,...style},sphere:{scale:.25,...style}});
    viewer.setStyle(filter,sticks({colorscheme:scheme}));
    if(custom)viewer.setStyle({...filter,elem:"C"},sticks(paint))
   }else viewer.addSurface($3Dmol.SurfaceType.VDW,{opacity:.87,...paint},filter)
  }
 }
 viewer.render()
}
async function preview(x,f,index){
 if(!f.sha&&$("offline").checked)throw Error("Download a local copy before using offline preview.");
 const version=++renderer, selection=selectionVersion;statusLine("Loading preview of "+f.name+"…");
 try{
  const response=await api("preview",{id:x.id,index,sha:f.sha},true);
  const fmt=format(f.name),isMap=["map","mrc"].includes(fmt);
  const raw=isMap?await response.arrayBuffer():await response.text();
  if(renderer!==version||selection!==selectionVersion||selected?.id!==x.id)return;
  if(!window.$3Dmol)throw Error("3Dmol.js is unavailable. See library installation instructions.");
  $("discovery").hidden=true;$("viewer").hidden=false;$("caption").textContent=x.accession;
  $("stylebar").hidden=isMap;$("contour").hidden=!isMap;put("chains");
  if(!viewer)viewer=$3Dmol.createViewer($("scene"),{backgroundColor:sceneBackground(),antialias:true});
  viewer.clear();viewer.resize();volume=null;
  if(isMap){
   const fields=new DataView(raw);
   const min=fields.getFloat32(76,true),max=fields.getFloat32(80,true),avg=fields.getFloat32(84,true);
   if(!(min<max))throw Error("Constant map. No isosurface available.");
   // Display maps alone in their local frame. No model/map alignment is implied.
   for(let i=0;i<3;i++)fields.setFloat32(196+i*4,0,true);
   volume=new $3Dmol.VolumeData(new Uint8Array(raw),"ccp4");
   $("level").min=min;$("level").max=max;$("level").value=avg+(max-avg)*.18;
   $("stride").textContent="Display stride "+response.headers.get("X-Stride")+" · local frame";
  }else if(response.headers.get("X-Structure")==="records"){
   const {records}=JSON.parse(raw);
   const select=node("select");
   records.forEach((r,i)=>select.append(node("option",(i+1)+" · "+(r.name||"Untitled")+" · "+r.format)));
   function display(){
    const r=records[select.selectedIndex];
    const atoms=r.atoms.map((elem,i)=>{
     const [x,y,z]=r.xyz[i];
     return {elem,x,y,z,atom:elem,index:i,serial:i+1,hetflag:true,bonds:[],bondOrder:[],properties:r.labels[i]};
    });
    for(const [a,b,order] of r.bonds){
     atoms[a].bonds.push(b);atoms[a].bondOrder.push(order);
     atoms[b].bonds.push(a);atoms[b].bondOrder.push(order);
    }
    viewer.clear();viewer.addModel().addAtoms(atoms);
    $("style").selectedIndex=1;
    draw();viewer.zoomTo();viewer.render();initialView=viewer.getView()
   }
   select.onchange=display;
   $("chains").append(select);
   display();
  }else{
   if(fmt==="cdxml")throw Error("Use the bundled Mac reader for CDXML.");
   // MDL MOL is one mol block. Keep its three header lines, even for untitled exports.
   let text=raw;
   if(fmt==="mol"){
    text=raw.replace(/\r\n?/g,"\n");
    const counts=text.split("\n",4)[3]||"";
    if(!counts.includes("V2000")||!/^M  END[ \t]*$/m.test(text))
     throw Error("MOL preview requires a complete MDL V2000 file. The original is unchanged.");
    if(text.startsWith("\n"))text="Untitled"+text;
   }
   const m=viewer.addModel(text,({mmcif:"cif",pdbqt:"pdb",mol:"sdf"})[fmt]||fmt);
   const atoms=m.selectedAtoms({});
   if(!atoms.length)throw Error("No readable atoms in this file.");
   const chains=[...new Set(atoms.map(a=>a.chain).filter(Boolean))].sort();
   if(chains.length&&atoms.some(a=>!a.chain)){for(const a of atoms)if(!a.chain)a.chain="";chains.push("")}
   for(const c of chains){const l=node("label"),box=node("input");box.type="checkbox";box.value=c;box.checked=true;box.onchange=draw;l.append(box,document.createTextNode(c||"Other"));$("chains").append(l)}
   $("style").selectedIndex=atoms.some(a=>a.atom==="CA"&&!a.hetflag)?0:1;
  }
  draw();viewer.zoomTo();viewer.render();initialView=viewer.getView();statusLine("Preview · "+f.name+" · "+(f.sha?"local":"temporary"))
 }catch(e){if(version===renderer){closeView();fail(e)}}
}
let prior="",polling=false;
async function poll(){
 if(polling)return;polling=true;
 try{
  const jobs=await api("jobs");
  const signature=jobs.map(j=>j.id+j.state).join(",");
  if(prior!==signature){
   await refresh();render();
   const latest=saved.find(x=>x.id===selected?.id);
   if(latest&&!drafts.has(latest.id)&&latest.history.length!==selected.history.length&&!document.activeElement.matches("input,textarea"))details(latest)
  }
  prior=signature;
  const active=jobs.filter(j=>["Queued","Running"].includes(j.state));
  $("queue").textContent="Downloads · "+active.length+" active";
  const run=active.find(j=>j.state==="Running");
  if(run)$("queue").textContent+=" · "+(run.checking?"Checking":run.total?Math.floor(100*run.done/run.total)+"%":bytes(run.done||0));
  put("jobs",...jobs.map(j=>{
   const box=node("div",null,"job"),progress=node("progress");
   if(j.total){progress.max=j.total;progress.value=j.done}
   box.append(node("strong",j.name),node("p",j.state+" · "+(j.checking?"Checking integrity":j.detail)));
   if(j.state==="Running"){
    box.append(progress,node("small",[bytes(j.done||0),j.total&&Math.floor(j.done*100/j.total)+"%",j.speed&&bytes(j.speed)+"/s",j.eta&&Math.ceil(j.eta)+" s left"].filter(Boolean).join(" · ")))
   }
   if(j.state!=="Complete"){
    const cancel=active.includes(j);
    box.append(action(cancel?"Cancel":"Retry",async()=>{if(!cancel&&$("offline").checked)throw Error("Offline mode is active.");await api(cancel?"cancel":"retry",{id:j.id});await poll()}))
   }else box.append(action("Details",()=>details(saved.find(x=>x.id===j.item))));
   return box
  }));
  if(!jobs.length)put("jobs",node("p","The queue is empty. Choose a file in Discover to start a download."))
 }finally{polling=false}
}
async function init(){
 await refresh();
 applyAppearance(prefs.appearance);
 $("settings").hidden=!!window.webkit?.messageHandlers?.appearance;
 systemDark.addEventListener("change",()=>applyAppearance(prefs.appearance));
 window.addEventListener("focus",()=>refresh().then(()=>applyAppearance(prefs.appearance)).catch(fail));
 $("appearance").onchange=async()=>{
  try{await prefer("appearance",$("appearance").value);applyAppearance(prefs.appearance)}
  catch(e){applyAppearance(prefs.appearance);$("settingsError").textContent=e.message}
 };
 $("toggleSide").append(icon("side"));$("toggleDetail").append(icon("detail"));$("magnifier").append(icon("search"));
 $("toggleSide").onclick=()=>panels(main.classList.contains("no-side"),innerWidth>1020&&main.classList.contains("inspect"));
 $("toggleDetail").onclick=()=>inspect(!main.classList.contains("inspect"));
 panels(innerWidth>760,false);
 document.querySelector("nav").append(...tabs.map((name,i)=>{
  const b=action(name,()=>showTab(i)); b.prepend(icon(["search","library","maps","paper","downloads","star"][i]));
  if(i===1||i===5)b.append(node("span"));return b
 }));
 for(const ext of ["pdb","cif","mmcif","pdbqt","map","mrc","sdf","mol","cdxml","mol2","xyz","gz"])$("format").append(node("option",ext));
 for(const [source,q] of [["RCSB","4HHB"],["EMDB","EMD-1003"],["AlphaFold","P69905"],["PubChem","Aspirin"],["Zenodo","protein"]]){
  const b=action("",()=>{$("source").value=source;$("query").value=q;return search()});
  b.dataset.source=source;b.append(icon(({RCSB:"protein",EMDB:"maps",AlphaFold:"protein",PubChem:"molecule",Zenodo:"paper"})[source]),node("b",q),node("small",source));
  $("examples").append(b)
 }
 for(const button of $("examples").children)button.title="Search public metadata";
 document.querySelector("form[role=search]").onsubmit=e=>{e.preventDefault();search()};
 $("prev").onclick=()=>search(page-1);$("next").onclick=()=>search(page+1);
 $("query").oninput=()=>{if(localTab())render();else if(!$("query").value)search()};
 $("query").onfocus=()=>{if(innerWidth<=760)panels(false,false)};
 $("source").onchange=()=>{prefer("source",$("source").value);render()};
 for(const id of ["res","org","mass","method","date","format"])$(id).oninput=render;
 $("clear").onclick=clearFilters;
 $("back").onclick=closeView;$("reset").onclick=()=>{viewer.setView(initialView);viewer.render()};
 $("full").onclick=()=>{$("full").textContent=$("viewer").classList.toggle("big")?"Collapse":"Expand";viewer.resize();viewer.render()};
 $("shot").onclick=()=>download(viewer.pngURI(),"oxiranyl.png");
 $("level").onchange=draw;
 $("style").onchange=$("color").onchange=$("customColor").onchange=()=>{showTone();draw()};
 $("resetTone").onclick=()=>{$("color").selectedIndex=0;showTone();draw()};
 $("colorCode").onchange=applyTone;
 $("colorCode").onkeydown=e=>{
  if(e.key==="Escape"){e.preventDefault();e.stopPropagation();showTone()}
  if(e.key==="Enter"){e.preventDefault();e.currentTarget.blur()}
 };
 $("gestures").ontoggle=()=>viewer?.resize();
 $("queue").onclick=()=>showTab(4);
 $("import").onclick=()=>$("files").click();
 $("files").onchange=async()=>{
  const files=[...$("files").files];$("files").value="";
  let origin=selectionVersion, place=epoch;
  for(const file of files){
   statusLine("Importing "+file.name);
   try{
    const record=await api("import",file,false,true);
    await refresh();
    if(selectionVersion!==origin||epoch!==place){render();continue}
    showTab(1);details(record);statusLine("Verified and stored "+file.name);
    origin=selectionVersion;place=epoch;
    if(files.length===1&&["mol","sdf","cdxml"].includes(format(file.name))){
     const local=record.local.find(f=>f.name===file.name);
     if(local)await preview(record,local)
    }
   }catch(e){fail(new Error("Could not import "+file.name+". "+e.message));break}
  }
 };
 $("settings").onclick=()=>{
  if($("preferences").open||$("lookup").open)return;
  $("storage").value=prefs.storage;$("settingsError").textContent="";$("apply").disabled=true;
  $("preferences").showModal()
 };
 $("storage").oninput=()=>{$("apply").disabled=$("storage").value===prefs.storage};
 $("dismiss").onclick=()=>$("preferences").close();
 $("apply").onclick=async()=>{try{await prefer("storage",$("storage").value);$("preferences").close()}catch(e){$("settingsError").textContent=e.message}};
 for(const id of ["cards","tableView"])$(id).onclick=async()=>{await prefer("cards",String(id==="cards"));render()};
 for(const side of ["left","right"]){
  const update=w=>document.documentElement.style.setProperty("--"+side,w+"px");
  if(+prefs[side])update(+prefs[side]);
  $(side).onpointerdown=e=>{
   $(side).setPointerCapture(e.pointerId);let w;
   $(side).onpointermove=p=>{w=Math.max(160,Math.min(innerWidth*.32,side==="left"?p.clientX-12:innerWidth-p.clientX-12));update(w);if(viewer&&!$("viewer").hidden)viewer.resize()};
   $(side).onpointerup=()=>{$(side).onpointermove=null;if(w)prefer(side,w)}
  }
 }
 document.onpointerdown=e=>{if(!$("context").contains(e.target))$("context").hidden=true};
 document.onkeydown=e=>{
  if($("preferences").open||$("lookup").open)return;
  if((e.ctrlKey||e.metaKey)&&e.key===","){e.preventDefault();$("settings").click();return}
  if(e.key==="Escape")$("context").hidden=true;
  if(e.key==="Escape"){if(!$("viewer").hidden)closeView();else if(innerWidth<=760)panels(false,false)}
  if((e.ctrlKey||e.metaKey)&&e.key==="k"){e.preventDefault();if(tab===4)showTab(0);closeView();$("query").focus()}
 };
 const offline=$("offline");
 async function mode(){
  const value=offline.checked;
  offline.disabled=true;
  try{
   await api("transfer-mode",{offline:value});
   render();statusLine(value?"Offline · queued downloads paused. Active transfers continue.":"Public search enabled · retry paused downloads individually.");
  }catch(e){offline.checked=true;fail(e)}
  finally{offline.disabled=false}
 }
 offline.onchange=mode;
 await mode();
 showTab(0);$("source").value=prefs.source||"All sources";render();await poll();setInterval(()=>poll().catch(fail),1200);
}
init().catch(fail);
