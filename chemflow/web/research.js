import {evidence as data} from './sar-data.js';
import {camera} from './pocket.js';
import {proteinLayer,proteinModel} from './protein.js';
import {raster,renderScale,turn} from './viewer.js';

const el=(tag,text='',cls='')=>Object.assign(document.createElement(tag),{textContent:text,className:cls});
const button=(text,onclick,cls='btn')=>Object.assign(el('button',text,cls),{onclick});
const link=(name,url)=>Object.assign(el('a',name),{href:url,target:'_blank',rel:'noreferrer noopener'});
const option=(values)=>{const sel=el('select');for(const [id,name] of values)sel.add(new Option(name,id));return sel};
function field(label,input){
  const wrap=el('label',label);wrap.append(input);return wrap;
}
function download(name,text){
  const a=el('a');a.href=URL.createObjectURL(new Blob([text],{type:'text/plain;charset=utf-8'}));
  a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),30000);
}
function table(columns,rows){
  const scroller=el('div','','scroll'),t=el('table'),head=t.createTHead().insertRow(),body=t.createTBody();
  for(const c of columns)head.append(el('th',c));
  for(const row of rows){
    const tr=body.insertRow();
    for(const v of row)tr.insertCell().append(v);
  }
  scroller.append(t);return scroller;
}
function metric(title,value,note){
  const wrap=el('div','','researchMetric');
  wrap.append(el('span',title),el('strong',value),el('small',note));return wrap;
}
export function sarView(target){
  const stats=el('section','','panel researchStats');
  const [tv,si,cc]=data.endpoints;
  stats.append(metric(tv.endpoint,tv.numeric,'Numeric measurements'),metric(si.endpoint,si.numeric,'Matched β5 pairs'),
    metric(cc.endpoint,cc.numeric,'Inhibitors · 48 h'),metric('Predictions','Withheld','No independent test series'));
  const block=el('section','','panel studyTable assayPanel'),top=el('div','','assayTop');
  const mode=option([['enzyme','Potency and selectivity'],['safety','Cell viability']]);
  mode.setAttribute('aria-label','Assay panel');
  const search=el('input');search.type='search';search.placeholder='Find a compound';search.setAttribute('aria-label','Find a compound');
  const note=el('p'),body=el('div'),caption=el('p'),source=el('p');
  top.append(mode,search);block.append(top,note,body,caption,source);
  const context=el('section','','panel studyTable');
  context.append(el('h2','What the measurements support'),
    el('p','Compounds 4 and 22 are a stereochemical comparison in Figure 3D. Their β5 IC50 values differ, but one pair cannot establish a general rule. Compound 104 has no numeric inhibition result.'),
    el('p','The numbered compounds belong to the publication. Compound 38 is carmaphycin B. CP-17 and the four docking edits have no matched records here.'),
    el('p','No verified structure set or independent series is bundled. Choose New study to assess a public panel with a specified target, endpoint and holdout. A receptor alone cannot supply assay labels.'));
  const refs=el('p');
  refs.append(link('CP-17 · separate enzyme assay','https://pmc.ncbi.nlm.nih.gov/articles/PMC11590128/'),'   ·   ',
    link('CP-17 · HeLa study','https://pmc.ncbi.nlm.nih.gov/articles/PMC6811414/'));
  context.append(refs);
  function refresh(){
    const enzyme=mode.value==='enzyme',src=data.sources[+!enzyme],q=search.value.toLowerCase().trim();
    const rows=(enzyme?data.panel:data.host).filter(r=>[r.name,r.id||''].join(' ').toLowerCase().includes(q));
    note.textContent=src.assay;
    const entry=(id)=>link(src.id+' · '+id,src.link);
    const measured=a=>a?a[0]+' ± '+a[1]:'No inhibition';
    body.replaceChildren(!rows.length?el('p','No matching record in this panel.'):enzyme?
      table(['Compound','Tv β5 · nM','pIC₅₀','Human β5 · nM','Human / Tv','log₁₀ ratio','Source'],
        rows.map(r=>[r.name,measured(r.tv),r.pIC50?.toFixed(2)??'—',measured(r.human),
          r.ratio==null?(r.published==='ND'?'—':r.published+'¹'):Number(r.ratio.toPrecision(4))+'×',
          r.logRatio?.toFixed(3)??'—',entry(r.id)])):
      table(['Compound','Role','CC₅₀ · µM','SD · µM','Source'],rows.map(r=>[r.name,r.control?'Control':'Inhibitor',
        (r.relation==='>'?'> ':'')+r.value,r.sd??'—',entry(r.name)])));
    caption.textContent=enzyme?'Ratios use human c20S β5 IC50 divided by Tv20S β5 IC50. Values above 1 favor Tv inhibition. ¹ Published lower bound only. No inhibition has no numeric value.':'Higher CC50 means more compound was required to reduce this readout by half. This does not establish a safe dose.';
    source.replaceChildren(link(src.author,src.link),' · '+src.table+' · '+src.license+'. '+src.limit);
  }
  mode.onchange=()=>{search.value='';refresh()};search.oninput=refresh;refresh();
  target.replaceChildren(stats,block,context);
  return {study:'sar',run:data.version,results:data};
}

function proteinCanvas(host,raw,study=false){
  const model=proteinModel(raw),canvas=el('canvas'),tools=el('div','','assayTop');
  const mode=option([['ribbon','Ribbons'],['surface','Surface']]);
  if(!raw.ranges.length)mode.value='surface';
  if(study)mode.add(new Option('Ligand only','off'));
  mode.setAttribute('aria-label','Representation');
  const colors=option([['chain','Chain'],['element','Element'],['neutral','Neutral']]);
  colors.setAttribute('aria-label','Surface color');
  const pose=el('select');pose.hidden=true;pose.setAttribute('aria-label','Docked pose');
  canvas.tabIndex=0;canvas.setAttribute('aria-label','Protein model. Drag or use arrow keys to rotate. Scroll to zoom.');
  const bounds=[0,1,2].map(k=>{
    let min=Infinity,max=-Infinity;
    for(const a of model.atoms){min=Math.min(min,a.point[k]);max=Math.max(max,a.point[k])}
    return [min,max];
  });
  const middle=bounds.map(([a,b])=>(a+b)/2),radius=Math.max(...bounds.map(([a,b])=>(b-a)/2));
  let basis=[[1,0,0],[0,1,0],[0,0,1]],zoom=1,drawId=0,drag,report,full=true,center=middle,layer=proteinLayer(model,middle);
  const home=()=>{basis=study?[[0,1,0],[0,0,1],[1,0,0]]:[[1,0,0],[0,1,0],[0,0,1]];zoom=1};
  home();
  function draw(){
    drawId=0;
    if(!canvas.isConnected||!canvas.clientWidth)return;
    const factor=renderScale(canvas.clientWidth,canvas.clientHeight);
    const w=canvas.width=Math.round(factor*canvas.clientWidth),h=canvas.height=Math.round(factor*canvas.clientHeight);
    const scale=.43*Math.min(w,h)*zoom/(full?radius+2:report.size*.61);
    const image=raster(canvas.getContext('2d'),w,h),view=camera(basis,full?middle:center,scale,w,h);
    colors.hidden=mode.value!=='surface';
    if(mode.value==='surface'&&full&&bounds.reduce((v,[a,b])=>v*(b-a+16),1)>18000000){
      mode.value='ribbon';info.textContent='Surface extent too large. Use a smaller assembly.';
    }
    if(mode.value!=='off')layer(image,view,scale,full,mode.value,study? .72:.89,colors.value);
    if(report){
      const current=report.poses[+pose.value];
      const points=current.atoms.map(([type,p],i)=>({...view.project(p),r:scale*(current.markers?.includes(i)? .34:.22),
        color:current.markers?.includes(i)?[20,145,129]:({N:[52,89,223],O:[219,44,51],S:[217,184,50]})[type[0]]||[213,135,35]}));
      for(const [i,j] of current.bonds??report.bonds)image.stick(points[i],points[j],scale*.16,0,false);
      for(const [i,j] of current.guides??[]){
        const color=[119,65,206],dash=!current.deposited;
        image.stick({...points[i],color},{...points[j],color},scale*(dash? .085:.21),0,dash);
      }
      for(const p of points)image.sphere(p);
    }
    image.finish();
  }
  const request=()=>{if(!drawId)drawId=requestAnimationFrame(draw)};
  const rotate=(a,b)=>{basis=basis.map(v=>turn(v,a,b));request()};
  canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY]};
  canvas.onpointermove=e=>{if(drag){rotate((e.clientX-drag[0])*.009,(e.clientY-drag[1])*.009);drag=[e.clientX,e.clientY]}};
  canvas.onlostpointercapture=()=>{drag=null};
  canvas.onwheel=e=>{e.preventDefault();zoom=Math.min(12,Math.max(.3,zoom*Math.exp(-e.deltaY*.001)));request()};
  canvas.onkeydown=e=>{
    if(e.key.startsWith('Arrow')){e.preventDefault();rotate(.12*((e.key==='ArrowRight')-(e.key==='ArrowLeft')),.12*((e.key==='ArrowDown')-(e.key==='ArrowUp')))}
  };
  const fit=button('Assembly',()=>{full=true;zoom=1;if(mode.value==='off')mode.value='ribbon';request()});
  const pocket=button('Pocket',()=>{full=false;center=report.center;zoom=study?1.36:1;request()});pocket.hidden=true;
  pose.onchange=mode.onchange=colors.onchange=request;
  tools.append(mode,colors,fit,pocket,pose);
  if(study)tools.append(button('Thr1 close-up',()=>{
    full=false;center=report.focus;zoom=3.5;request();
  }),button('Reset view',()=>{home();pocket.click()}));
  const info=el('p',raw.chains+' chains · '+raw.residues.toLocaleString()+' residues · '+raw.heavyAtoms.toLocaleString()+' protein heavy atoms'+
    (raw.resolution?' · '+raw.resolution+' Å':'')+(!raw.ranges.length?' · No deposited helix or sheet ranges.':''));
  const excluded=Object.entries(raw.excluded).map(([k,n])=>k+' × '+n);
  host.replaceChildren(tools,canvas,info,el('p',excluded.length?'Excluded from protein display · '+excluded.join(', '):'No hetero records excluded.'));
  if(study){
    info.nextSibling.remove();
    info.textContent='Drag to rotate · Scroll to zoom · Arrow keys to rotate with keyboard';
  }
  const observer=new ResizeObserver(request);observer.observe(canvas);request();
  return {close(){observer.disconnect();cancelAnimationFrame(drawId)},select(i){pose.value=String(i);request()},show(r){
    report=r;center=r.center;layer=proteinLayer(model,center);pocket.hidden=pose.hidden=false;
    pose.replaceChildren(...r.poses.map((p,i)=>new Option(p.label??('Pose '+(i+1)+' · '+p.score+' kcal/mol'),i)));
    pose.hidden=study;
    mode.value='surface';colors.value=study?'neutral':'element';pocket.click();
  }};
}

export function sessionReview(target,recent){
  if(!recent.size)return;
  const box=el('section','','panel studyTable');
  box.append(el('h2','Latest session checks'),el('p','These exploratory runs are separate from the published evidence and saved summary. Cleared on reload.'));
  const rows=[];
  for(const [action,r] of recent){
    const caption=r.reason||(action==='dock'?r.poses.length+' poses · '+r.source.source+' · '+r.poses[0].score+' kcal/mol':
      action==='bbb'?'BBB+ score '+r.score.toFixed(3):r.endpoint+' · '+r.target+' · holdout MAE '+r.holdout.mae.toFixed(3));
    rows.push([action.toUpperCase(),r.formula,r.status,caption,
      button('Save JSON',()=>download('Oxiranyl-'+action+'-session.json',JSON.stringify(r,null,2)))]);
  }
  box.append(table(['Study','Ligand','Outcome','Result or reason','Report'],rows));
  target.prepend(box);
}

export function studySetup(target,type,onSave,changeTab,current){
  const grid=el('div','','researchGrid'),panel=el('section','','panel studyForm'),out=el('section','','panel customOutput');
  const form=el('div'),plot=el('div'),feedback=el('p'),results=el('div');
  feedback.setAttribute('role','status');
  const kind=option([['dock','Noncovalent docking'],['bbb','BBB classification'],['sar','SAR and selectivity']]);kind.value=type;
  const protein=option([['8p0t','Tv20S · 8P0T'],['9rkz','Human 20S · 9RKZ'],['upload','Import PDB or mmCIF'],['1iep','ABL · 1IEP control']]);
  const file=accept=>Object.assign(el('input'),{type:'file',accept});
  const coords=file('.pdb,.cif,.mmcif'),rigid=file('.pdbqt'),ligand=file('.mol,.sdf,.smi'),assays=file('.csv');
  const smiles=el('textarea');smiles.placeholder='Paste one isomeric SMILES';smiles.rows=2;smiles.spellcheck=false;
  const center=['X','Y','Z','Side'].map(k=>{const x=el('input');x.type='number';x.step='any';x.placeholder=k;if(k==='Side')x.value=20;return x});
  const box=el('div','','searchBox');center.forEach((x,i)=>box.append(field(['X','Y','Z','Side'][i]+' · Å',x)));
  const coordField=field('Protein coordinates',coords);
  const dockFields=el('div','','inputGroup'),modelFields=el('div','','inputGroup');
  const inspect=button('View protein',()=>send('structure')); // Coordinates only.
  dockFields.append(field('Protein',protein),coordField,inspect,
    field('Reviewed rigid receptor · PDBQT',rigid),box,
    el('p','The model supplies the coordinate frame. Verify protonation, omitted components and binding site before using a prepared receptor. No automatic adduct removal.'));
  const template=button('Download CSV template',()=>download('Oxiranyl-assay-template.csv',data.columns.join(',')+'\r\n'));
  const instructions=el('details');
  instructions.append(el('summary','Panel requirements'),el('p','One public protocol. IC50 for a target, SI for paired IC50s, or CC50 for one host cell line. Specify the target or cell line, time in hours, units, SD, publication DOI, series and independent replicate count. SI uses the countertarget over target.'),
    el('p','Use M, mM, µM or nM. Use =, < or > for relation. Define development and holdout in split. Provide a minimum of 60 + 20 structures and 6 + 3 independent series. CC0 or CC BY 4.0 only. Verify identities and replicate quality before import. Do not reuse the holdout for tuning.'));
  modelFields.append(field('Reviewed public assay panel · CSV',assays),template,instructions);
  const reviewed=Object.assign(el('input'),{type:'checkbox'}),agreement=el('label','','reviewAgreement');
  agreement.append(reviewed,'I reviewed the public or synthetic inputs and their intended use.');
  const run=button('Run study',()=>send(kind.value),'btn primary');
  const useCurrent=button('Use '+(current?.name||'workspace ligand'),()=>{
    ligand.value='';smiles.value=current.block;clear();
  });
  useCurrent.hidden=!current;
  form.append(field('Study',kind),dockFields,field('Ligand · MOL, SDF or SMILES',ligand),field('Or enter a structure',smiles),
    useCurrent,modelFields,agreement,run,feedback);
  panel.append(form);out.append(plot,results);grid.append(panel,out);target.replaceChildren(grid);
  let viewer,revision=0,busy=false;
  function clear(){
    revision++;onSave(null);feedback.textContent='';results.replaceChildren();reviewed.checked=false;
    viewer?.close();viewer=null;
    plot.replaceChildren(el('h2',kind.value==='dock'?'Structure preview':kind.value==='bbb'?'BBB classification':'Endpoint assessment'),
      el('p',kind.value==='dock'?'View a preset or import one protein coordinate model. Raw density maps need a fitted atomic model. Choose Surface or Ribbons after loading.':
        kind.value==='bbb'?'This study uses the ligand only. The BBB_Martins score does not estimate brain concentration.':
        'A ligand and matched measurements are required. The built-in evidence is too small for fitting. Cytotoxicity is assessed as a cell-specific safety liability.'));
    run.disabled=busy;
  }
  function update() {
    changeTab(kind.value);
    dockFields.hidden=kind.value!=='dock';modelFields.hidden=kind.value!=='sar';coordField.hidden=protein.value!=='upload';clear();
  }
  kind.onchange=update;
  protein.onchange=()=>{center.slice(0,3).forEach(x=>x.value='');update()};
  coords.onchange=update;
  for(const control of [rigid,ligand,smiles,assays,...center])control.oninput=()=>{
    if(results.childNodes.length||busy)clear();
    else feedback.textContent='';
    reviewed.checked=false;
  };
  update();
  async function read(input,max){
    const f=input.files[0];if(!f||f.size>max)throw Error('Choose a supported file within the size limit of '+max/1000000+' MB.');
    return f.text();
  }
  async function post(job){
    const res=await fetch('/custom-study',{method:'POST',headers:{'X-Oxiranyl-Study':'public'},body:JSON.stringify({...job,confirmed:true})});
    if(!res.ok)throw Error(await res.text());
    return res.json();
  }
  async function send(action){
    if(busy)return;
    if(action!=='structure'&&!reviewed.checked){feedback.textContent='Confirm the reviewed inputs before running.';return}
    const ticket=++revision;
    busy=inspect.disabled=run.disabled=true;feedback.textContent='Checking inputs…';onSave(null);results.replaceChildren();
    try{
      const job={action};
      if(action==='structure'||action==='dock'){
        job.protein=protein.value;
        if(job.protein==='upload'){
          job.coordinates=await read(coords,24000000);job.protein=/\.pdb$/i.test(coords.files[0].name)?'pdb':'cif';
        }
        const data=await post({...job,action:'structure'});
        if(ticket!==revision)return;
        viewer?.close();viewer=proteinCanvas(plot,data);job.coordinateSHA=data.sha256;
        if(action==='structure'){onSave(data);feedback.textContent='Protein coordinates loaded.';return}
        job.receptor=await read(rigid,12000000);
        if(center.some(x=>!x.value.trim()))throw Error('Set a search center and side length in Å.');
        job.center=center.slice(0,3).map(x=>+x.value);job.size=+center[3].value;
      }
      if(smiles.value.trim()&&ligand.files.length)throw Error('Choose either a file or a SMILES.');
      job.ligand=smiles.value.trim()||await read(ligand,300000);
      if(action==='sar'&&assays.files.length)job.panel=await read(assays,3000000);
      if(ticket!==revision)return;
      feedback.textContent='Running locally…';
      const r=await post(job);
      if(ticket!==revision)return;
      feedback.textContent='Study finished.';onSave(r);
      if(action!=='dock')plot.replaceChildren();
      results.append(el('h2',r.status+' · '+r.formula),el('p',r.smiles));
      if(action==='dock'){
        if(r.source.sha256!==job.coordinateSHA)throw Error('Coordinate mismatch.');
        viewer.show(r);
        results.append(button('Save poses',()=>download('Oxiranyl-poses.pdbqt',r.pdbqt)),el('p','Ligand stays in front. Selected pose scores are in kcal/mol.'));
      }
      if(r.score!=null)results.append(metric('BBB+ model score',r.score.toFixed(3),r.model+' · '+r.version));
      if(r.prediction!=null)results.append(metric(r.endpoint==='SI'?'log₁₀ ratio':r.endpoint==='CC50'?'pCC₅₀':'pIC₅₀',r.prediction.toFixed(3),'Empirical interval · '+r.interval.map(x=>x.toFixed(2)).join(' to ')));
      if(r.counts)results.append(el('p',r.target+' · '+r.protocol+' · '+r.time_h+' h · '+r.counts[0]+' development and '+r.counts[1]+' holdout records.'));
      if(r.evidenceScope)results.append(el('p',r.evidenceScope));
      if(r.inventory){
        const audit=el('details');
        audit.append(el('summary','Panel inventory · '+r.inventory.length+' records · '+r.excluded.length+' bounds excluded from fitting'),
          table(['Observation','Series','Source','Partition','Use'],r.inventory.map(a=>[a.id,a.series,a.source,a.split,
            a.relation==='='?'Point candidate':a.relation+' bound'])));
        results.append(audit);
      }
      for(const [title,m] of [['Grouped development',r.development],['Holdout',r.holdout]])if(m){
        results.append(el('h2',title),el('p',m.n+' records · '+m.groups+' groups · '+(m.abstention*100).toFixed(1)+'% withheld'));
        if(m.bySeries){
          const audit=el('details'),pct=x=>(100*x).toFixed(1)+'%';
          results.append(el('p',m.called+' called · '+m.abstained+' abstained · 95% grouped bootstrap coverage range '+m.coverage95.map(pct).join(' to ')));
          audit.append(el('summary','Review calls and abstentions by series'),
            table(['Series','Eligible','Called','Abstained','Called MAE'],Object.entries(m.bySeries).map(([name,s])=>
              [name,s.n,s.called,s.abstained,s.mae==null?'—':s.mae.toFixed(3)])),
            table(['Observation','Series','Observed','Predicted','Nearest similarity'],m.rows.map(x=>
              [x.id,x.series,x.observed.toFixed(3),x.predicted==null?'Abstained':x.predicted.toFixed(3),x.nearest.toFixed(3)])));
          results.append(audit);
          if(m.mae95)results.append(el('p','Called points only · 95% grouped bootstrap MAE range '+m.mae95.map(x=>x.toFixed(3)).join(' to ')+' · '+m.maeDraws+' of 500 draws with calls.'));
          if(m.mae==null)results.append(el('p','Overall error withheld with fewer than three predictions.'));
        }
        if(m.mae!=null)results.append(el('p','Called MAE '+m.mae.toFixed(3)+' · Median baseline '+m.medianMAE.toFixed(3)+' · RMSE '+m.rmse.toFixed(3)+' · Spearman '+m.spearman.toFixed(3)));
      }
      if(r.reason||r.limit)results.append(el('p',r.reason||r.limit));
      results.append(el('p','Latest result available in Validation for this session. Export to keep a copy.'));
    }catch(error){if(ticket===revision)feedback.textContent=error.message}
    finally{busy=inspect.disabled=run.disabled=false}
  }
  return ()=>{revision++;viewer?.close()};
}

// Keep measured distances out of the ligand bond graph and preserve Vina order.
export function covalentGeometry(tv,run=carfilzomib){
  const site=tv.sites.find(s=>s.chain==='L'&&s.component==='DA');
  if(tv.entry!=='8P0T'||tv.sha256!==run.source.sha256||!site||site.link.ligand!=='C51'||site.link.atom!=='N')
    throw Error('Unexpected 8P0T reference.');
  const index=name=>tv.names.indexOf(name);
  const expected=[['O47','C45'],['N53','C54']];
  const connected=(x,y,bonds)=>bonds.some(([i,j])=>i===x&&j===y||i===y&&j===x);
  const ring=['O47','C45','C54','N53','C50','C48'];
  if(!ring.every((a,i)=>connected(index(a),index(ring[(i+1)%6]),tv.bonds))||
    !['C48','C49','C50','C51','O52','N53','O47'].every(a=>tv.atoms[index(a)]===a[0]))
    throw Error('Unexpected X5C connectivity.');
  const dist=(a,b)=>Math.hypot(...a.map((v,i)=>v-b[i]));
  const anchors=expected.map(([a])=>site.xyz[index(a)]);
  const deposited=expected.map(([a,b],i)=>({atoms:[a,b],distance:dist(anchors[i],site.xyz[index(b)])}));
  const {ketone,oxygen,alpha,beta,epoxideO}=run.warhead;
  const poses=run.poses.map(({atoms,score},i)=>{
    if(atoms.length!==52||![ketone,alpha,beta].every(k=>atoms[k][0]==='C')||
        ![oxygen,epoxideO].every(k=>atoms[k][0][0]==='O')||
        ![[ketone,oxygen],[ketone,alpha],[alpha,beta],[alpha,epoxideO],[beta,epoxideO]].every(([x,y])=>connected(x,y,run.bonds)))
      throw Error('Unexpected carfilzomib atom map.');
    return {rank:i+1,score,ketoneToO47:dist(atoms[ketone][1],anchors[0]),
      betaToN53:dist(atoms[beta][1],anchors[1]),alphaToN53:dist(atoms[alpha][1],anchors[1])};
  });
  return {anchors,deposited,poses,reference:'8P0T · L · X5C (CP-17). Distances in Å to reacted Thr positions. No carfilzomib adduct modeled.'};
}

export function carfilzomibView(target,tv,raw){
  const run=carfilzomib,geometry=covalentGeometry(tv);
  if(raw.sha256!==tv.sha256)throw Error('Protein display frame mismatch.');
  const site=tv.sites.find(s=>s.chain==='L'),idx=name=>tv.names.indexOf(name);
  const guides=geometry.deposited.map(g=>g.atoms.map(idx));
  const reference={label:'CP-17 · X5C',deposited:true,guides,markers:guides.map(g=>g[0]),
    atoms:tv.atoms.map((a,i)=>[a,site.xyz[i]]),bonds:tv.bonds};
  const frames=run.poses.map(p=>({...p,atoms:[...p.atoms,['O',geometry.anchors[0]],['N',geometry.anchors[1]]],
    markers:[52,53],guides:[[run.warhead.ketone,52],[run.warhead.beta,53]]}));
  const grid=el('div','','researchGrid cfz'),panel=el('section','','panel studyTable'),plot=el('section','','panel customOutput');
  const host=el('div'),caption=el('p'),tabs=el('div','','tabs'),body=el('div'),readout=el('p');
  readout.setAttribute('role','status');
  const prediction=button('Carfilzomib',()=>show(false),''),adduct=button('CP-17 adduct',()=>show(true),'');
  tabs.append(prediction,adduct);
  panel.append(tabs,body,readout);
  plot.append(host,caption);grid.append(plot,panel);target.replaceChildren(grid);
  const viewer=proteinCanvas(host,{...run.source,...raw},true);
  const [o,n]=geometry.anchors;
  viewer.show({...run,focus:o.map((v,k)=>(v+n[k])/2),poses:[...frames,reference]});
  const fmt=v=>v.toFixed(2);
  const rows=geometry.poses.map((p,i)=>[button('Pose '+p.rank,()=>choose(i),''),p.score.toFixed(3),fmt(p.ketoneToO47),fmt(p.betaToN53)]);
  const scores=table(['Rank','Vina','C···O','Cβ···N'],rows);
  let selected=0;
  function choose(i){
    selected=i;viewer.select(i);
    rows.forEach(([b],j)=>b.setAttribute('aria-pressed',String(i===j)));
    const p=geometry.poses[i];
    const warning=Math.min(p.ketoneToO47,p.betaToN53)<1?' Severe overlap with the reference.':'';
    readout.textContent='Pose '+p.rank+' · Ketone C to O47 '+fmt(p.ketoneToO47)+' Å. Epoxide Cβ to N53 '+fmt(p.betaToN53)+' Å.'+warning;
  }
  function show(bound){
    for(const b of [prediction,adduct]){
      const on=bound?b===adduct:b===prediction;
      b.classList.toggle('active',on);b.setAttribute('aria-pressed',String(on));
    }
    const source=el('p');
    if(bound){
      viewer.select(frames.length);
      source.append(link('8P0T · experimental structure','https://www.rcsb.org/structure/8P0T'),' · ',
        link('X5C component','https://www.rcsb.org/ligand/X5C'));
      body.replaceChildren(el('h2','Deposited covalent bonds'),
        el('p','CP-17 and the catalytic threonine form one component in the deposited model, X5C.'),
        table(['X5C atoms','Length'],geometry.deposited.map(g=>[g.atoms.join(' – '),fmt(g.distance)+' Å'])),
        el('p','The model contains a six-membered ring. The separate C51–N link to Thr2 joins the protein backbone.'),
        source);
      caption.textContent='Solid violet bonds · CP-17 adduct in 8P0T, chain L. Teal marks O47 and N53.';
      readout.textContent='The deposited ring does not establish the reaction product for carfilzomib.';
    }else{
      source.append(link('PubChem · 11556711','https://pubchem.ncbi.nlm.nih.gov/compound/11556711'),' · ',
        link('Tv20S assay · Fig. 7b','https://pmc.ncbi.nlm.nih.gov/articles/PMC11590128/'));
      body.replaceChildren(el('h2','Pose geometry'),el('p','Select a pose. Vina scores in kcal/mol. Distances in Å to the CP-17 reference.'),
        scores,el('h2','Covalent binding check'),
        el('p','The receptor omitted catalytic Thr1 with X5C. These distances use its reacted position as a guide. Vina scored the free ligand without forming bonds.'),source);
      caption.textContent='Violet dashes mark distances to O47 and N53 in teal. The CP-17 adduct tab shows the deposited bonds.';
      choose(selected);
    }
  }
  show(false);
  return {close:viewer.close,results:{...run,geometry,reference:{names:tv.names,atoms:tv.atoms,bonds:tv.bonds,site}}};
}

// Saved public cfz-1 run. Per-pose atoms follow the verified PDBQT heavy-atom order.
export const carfilzomib={
  action:"dock",
  python:"3.13.17",
  rdkit:"2026.9.3",
  gemmi:"0.7.5",
  smiles:"CC(C)C[C@H](NC(=O)[C@H](CCc1ccccc1)NC(=O)CN1CCOCC1)C(=O)N[C@@H](Cc1ccccc1)C(=O)N[C@@H](CC(C)C)C(=O)[C@@]1(C)CO1",
  formula:"C40H57N5O7",
  ligandSHA256:"61b1a22abd0d828af81bff727c8258643531807c270abdbb256d22aaadd3358a",
  status:"Exploratory",
  poses:[
    {"score":-9.182,"atoms":[["C",[136.158,167.712,171.455]],["OA",[135.218,167.358,172.169]],["N",[135.973,168.265,170.214]],["C",[137.623,167.578,171.907]],["C",[138.441,166.541,171.115]],["C",[138.18,165.03,171.316]],["C",[137.912,164.267,170.021]],["C",[139.255,164.322,172.139]],["N",[137.632,167.349,173.345]],["C",[138.6,167.858,174.176]],["OA",[139.548,168.525,173.763]],["C",[138.385,167.555,175.671]],["C",[138.504,168.82,176.541]],["C",[137.183,169.536,176.869]],["A",[135.934,168.77,176.512]],["A",[135.178,169.122,175.386]],["A",[135.509,167.694,177.303]],["A",[134.024,168.41,175.056]],["A",[134.358,166.979,176.969]],["A",[133.616,167.337,175.845]],["N",[139.311,166.508,176.076]],["C",[139.2,165.843,177.278]],["OA",[138.26,166.038,178.044]],["C",[140.354,164.855,177.518]],["NA",[140.007,163.446,177.229]],["C",[141.178,162.704,176.719]],["C",[139.441,162.77,178.419]],["C",[141.932,161.933,177.813]],["C",[139.719,161.259,178.422]],["OA",[141.122,160.96,178.486]],["C",[134.649,168.373,169.6]],["C",[134.589,169.555,168.621]],["A",[133.231,170.217,168.566]],["A",[132.312,170.025,169.608]],["A",[132.871,171.027,167.481]],["A",[131.051,170.618,169.557]],["A",[131.609,171.62,167.435]],["A",[130.699,171.413,168.469]],["C",[134.392,167.031,168.89]],["OA",[133.782,166.113,169.443]],["N",[134.875,166.928,167.608]],["C",[134.63,165.742,166.784]],["C",[134.288,166.183,165.349]],["C",[135.378,165.877,164.3]],["C",[135.881,167.142,163.601]],["C",[134.827,164.917,163.24]],["C",[135.901,164.9,166.86]],["OA",[137.033,165.377,166.814]],["C",[135.711,163.437,167.095]],["C",[135.925,162.502,165.919]],["OA",[136.917,162.665,166.937]],["C",[134.841,162.959,168.216]]]},
    {"score":-9.134,"atoms":[["C",[134.442,168.333,170.463]],["OA",[134.173,167.13,170.437]],["N",[135.526,168.831,171.14]],["C",[133.59,169.377,169.721]],["C",[132.155,169.528,170.259]],["C",[131.148,170.451,169.537]],["C",[130.179,171.169,170.473]],["C",[131.801,171.448,168.58]],["N",[133.646,169.075,168.297]],["C",[134.774,169.271,167.537]],["OA",[135.813,169.743,167.996]],["C",[134.642,168.824,166.069]],["C",[134.464,167.299,165.942]],["C",[135.728,166.454,166.169]],["A",[135.497,165.13,166.853]],["A",[134.908,165.076,168.124]],["A",[135.871,163.931,166.229]],["A",[134.693,163.85,168.754]],["A",[135.65,162.705,166.859]],["A",[135.061,162.665,168.121]],["N",[135.789,169.317,165.322]],["C",[135.686,170.313,164.375]],["OA",[134.63,170.903,164.165]],["C",[137.018,170.587,163.655]],["NA",[137.821,171.666,164.27]],["C",[139.032,171.122,164.92]],["C",[138.186,172.705,163.28]],["C",[140.279,171.176,164.024]],["C",[139.508,173.406,163.625]],["OA",[140.626,172.505,163.61]],["C",[136.379,167.982,171.973]],["C",[137.793,167.871,171.382]],["A",[138.017,166.595,170.606]],["A",[138.443,166.649,169.27]],["A",[137.806,165.345,171.202]],["A",[138.634,165.476,168.541]],["A",[138.002,164.174,170.471]],["A",[138.411,164.239,169.14]],["C",[136.395,168.628,173.372]],["OA",[136.482,169.849,173.519]],["N",[136.298,167.761,174.433]],["C",[136.217,168.241,175.815]],["C",[134.933,167.694,176.466]],["C",[133.709,167.625,175.528]],["C",[133.165,169.013,175.182]],["C",[132.591,166.811,176.188]],["C",[137.486,167.758,176.51]],["OA",[137.781,166.571,176.634]],["C",[138.435,168.82,176.965]],["C",[138.24,169.388,178.358]],["OA",[139.257,168.421,178.079]],["C",[139.159,169.664,175.963]]]},
    {"score":-9.056,"atoms":[["C",[136.037,166.628,167.149]],["OA",[137.056,166.509,166.465]],["N",[134.869,167.142,166.647]],["C",[135.987,166.191,168.624]],["C",[135.525,164.739,168.843]],["C",[136.257,163.576,168.134]],["C",[136.713,162.463,169.074]],["C",[135.487,162.992,166.951]],["N",[135.195,167.169,169.356]],["C",[135.701,168.374,169.778]],["OA",[136.871,168.707,169.593]],["C",[134.677,169.291,170.475]],["C",[134.365,170.549,169.644]],["C",[133.634,170.31,168.312]],["A",[132.227,170.848,168.25]],["A",[131.831,171.693,167.204]],["A",[131.292,170.512,169.239]],["A",[130.528,172.188,167.148]],["A",[129.986,171.002,169.177]],["A",[129.605,171.84,168.132]],["N",[135.162,169.608,171.81]],["C",[135.183,168.682,172.832]],["OA",[134.872,167.509,172.651]],["C",[135.644,169.287,174.169]],["NA",[136.09,168.282,175.158]],["C",[137.329,168.718,175.836]],["C",[135.031,167.987,176.151]],["C",[137.072,169.419,177.179]],["C",[135.605,167.559,177.511]],["OA",[136.381,168.597,178.129]],["C",[134.779,167.69,165.293]],["C",[135.846,168.771,165.063]],["A",[135.32,169.982,164.327]],["A",[136.116,170.622,163.366]],["A",[134.038,170.482,164.592]],["A",[135.645,171.751,162.696]],["A",[133.569,171.609,163.917]],["A",[134.373,172.246,162.974]],["C",[134.958,166.499,164.333]],["OA",[134.2,165.526,164.361]],["N",[136.002,166.596,163.445]],["C",[136.239,165.577,162.42]],["C",[136.387,166.262,161.049]],["C",[136.421,167.805,161.096]],["C",[135.581,168.437,159.984]],["C",[137.866,168.299,160.961]],["C",[137.497,164.826,162.847]],["OA",[138.561,165.383,163.111]],["C",[137.355,163.35,163.029]],["C",[138.524,162.474,162.618]],["OA",[138.275,162.796,163.99]],["C",[135.997,162.722,163.075]]]},
    {"score":-8.966,"atoms":[["C",[134.472,169.121,171.054]],["OA",[135.068,170.185,170.88]],["N",[133.574,168.622,170.144]],["C",[134.697,168.251,172.303]],["C",[134.534,169,173.638]],["C",[134.05,168.245,174.898]],["C",[135.082,168.184,176.021]],["C",[132.707,168.738,175.435]],["N",[135.986,167.588,172.164]],["C",[136.227,166.615,171.225]],["OA",[135.363,166.21,170.448]],["C",[137.676,166.092,171.201]],["C",[137.745,164.589,170.873]],["C",[138.401,164.223,169.532]],["A",[137.469,163.637,168.502]],["A",[136.108,163.46,168.789]],["A",[137.949,163.258,167.241]],["A",[135.247,162.919,167.834]],["A",[137.084,162.722,166.284]],["A",[135.734,162.553,166.581]],["N",[138.315,166.419,172.467]],["C",[139.538,167.05,172.541]],["OA",[140.123,167.452,171.539]],["C",[140.046,167.193,173.986]],["NA",[139.013,167.649,174.941]],["C",[138.774,166.636,175.989]],["C",[139.372,168.951,175.55]],["C",[139.58,166.887,177.273]],["C",[138.784,169.122,176.959]],["OA",[139.296,168.152,177.887]],["C",[133.178,169.373,168.952]],["C",[132.93,170.852,169.287]],["A",[131.517,171.302,168.996]],["A",[130.511,171.129,169.959]],["A",[131.191,171.895,167.77]],["A",[129.201,171.525,169.691]],["A",[129.88,172.293,167.507]],["A",[128.885,172.104,168.465]],["C",[134.322,169.203,167.935]],["OA",[135.101,170.125,167.678]],["N",[134.422,167.967,167.345]],["C",[135.512,167.638,166.423]],["C",[136.627,166.91,167.195]],["C",[137.974,167.661,167.251]],["C",[137.987,168.895,166.345]],["C",[139.111,166.726,166.824]],["C",[134.895,166.78,165.322]],["OA",[133.825,166.187,165.445]],["C",[135.617,166.766,164.014]],["C",[136.481,165.558,163.7]],["OA",[135.18,165.719,163.125]],["C",[135.932,168.05,163.311]]]},
    {"score":-8.938,"atoms":[["C",[135.759,166.163,167.485]],["OA",[136.878,166.51,167.864]],["N",[135.423,164.847,167.287]],["C",[134.635,167.178,167.215]],["C",[134.806,167.989,165.918]],["C",[135.153,169.495,165.983]],["C",[136.649,169.785,166.08]],["C",[134.522,170.322,164.865]],["N",[134.484,168.008,168.402]],["C",[134.17,167.495,169.637]],["OA",[133.965,166.296,169.828]],["C",[134.125,168.536,170.772]],["C",[133.637,169.911,170.278]],["C",[132.112,170.087,170.182]],["A",[131.636,170.915,169.015]],["A",[132.434,171.065,167.873]],["A",[130.387,171.55,169.056]],["A",[131.991,171.83,166.794]],["A",[129.942,172.31,167.972]],["A",[130.744,172.449,166.841]],["N",[135.435,168.6,171.402]],["C",[135.617,168.419,172.757]],["OA",[134.691,168.108,173.5]],["C",[137.076,168.635,173.193]],["NA",[137.335,168.293,174.608]],["C",[138.67,167.682,174.771]],["C",[137.194,169.477,175.489]],["C",[139.756,168.692,175.176]],["C",[138.082,169.386,176.739]],["OA",[139.481,169.358,176.416]],["C",[136.405,163.768,167.407]],["C",[136.323,163.097,168.786]],["A",[137.676,162.823,169.399]],["A",[138.434,161.724,168.967]],["A",[138.193,163.655,170.4]],["A",[139.677,161.453,169.541]],["A",[139.437,163.383,170.969]],["A",[140.177,162.281,170.543]],["C",[136.095,162.776,166.27]],["OA",[135.368,161.796,166.448]],["N",[136.67,163.057,165.055]],["C",[136.395,162.247,163.866]],["C",[135.82,163.15,162.759]],["C",[135.825,164.658,163.085]],["C",[134.475,165.14,163.621]],["C",[136.169,165.463,161.827]],["C",[137.72,161.599,163.474]],["OA",[138.632,162.206,162.918]],["C",[137.908,160.177,163.892]],["C",[137.241,159.102,163.054]],["OA",[138.639,159.385,162.935]],["C",[138.24,159.845,165.315]]]}
  ],
  bonds:[[6,5],[5,7],[5,4],[4,3],[3,8],[8,9],[9,10],[9,11],[11,12],[12,13],[13,14],[14,15],[15,17],[17,19],[19,18],[18,16],[11,20],[20,21],[21,22],[21,23],[23,24],[24,25],[25,27],[27,29],[29,28],[28,26],[3,0],[0,1],[0,2],[2,30],[30,31],[31,32],[32,33],[33,35],[35,37],[37,36],[36,34],[30,38],[38,39],[38,40],[40,41],[41,42],[42,43],[43,44],[43,45],[41,46],[46,47],[46,48],[48,51],[48,49],[49,50],[16,14],[26,24],[34,32],[50,48]],
  source:{"sha256":"1c5b22afdff4d377d8c1f734cd66e517ea7be48fbd9c9f1f43cde60ba13e1346","source":"8p0t","excluded":{"X5C":4},"chains":28,"residues":6130,"heavyAtoms":47550,"resolution":2.65},
  retained:12953,
  receptorSHA256:"5a62dc3adc4034fbc84162cee0890e4f192f5557e379012230894720dd2078a7",
  ligandPDBQTSHA256:"e63fdea013a63cda345c0e63812119b67aa9a68fae588b1472ba655b8d4032c9",
  vinaSHA256:"e0c4b2715e0c1a74f6e92d0f3be0328ac97542eafbc111e6b1efad897a73cce5",
  meeko:"0.8.0",
  command:["--receptor","receptor.pdbqt","--ligand","ligand.pdbqt","--out","poses.pdbqt","--cpu","2","--seed","1701","--exhaustiveness","4","--num_modes","5","--center_x","134.782","--size_x","24.0","--center_y","167.762","--size_y","24.0","--center_z","171.667","--size_z","24.0"],
  center:[134.782,167.762,171.667],
  size:24,
  limit:"Single noncovalent rigid-receptor search. No binding or selectivity validation.",
  started:"2026-12-16T00:19:59.584116+00:00",
  platform:"Windows-11-10.0.26200-SP0",
  input:"CC(C)C[C@@H](C(=O)[C@]1(CO1)C)NC(=O)[C@H](CC2=CC=CC=C2)NC(=O)[C@H](CC(C)C)NC(=O)[C@H](CCC3=CC=CC=C3)NC(=O)CN4CCOCC4",
  inchiKey:"BLMPQMFVWMYDKT-NZTKNTHTSA-N",
  originalReceptor:"60dc2d8cab2f977da1776f6800705789d557c3b84971ac32923f9a7ca1ef8f9f",
  renamed:[["K",191,"GLU","O"],["K",191,"GLU","OXT"],["M",224,"HIS","O"],["M",224,"HIS","OXT"],["X",206,"ASP","O"],["X",206,"ASP","OXT"],["Y",191,"GLU","O"],["Y",191,"GLU","OXT"]],
  hashes:{"command.json":"9045d858678ef0c8d8495f25452dcb01c7cd61ffff00d3254c426af5595e80ac","exit.txt":"5feceb66ffc86f38d952786c6d696c79c2dbc239dd4e91b46729d73a27fb57e9","input.smi":"61b1a22abd0d828af81bff727c8258643531807c270abdbb256d22aaadd3358a","ligand.pdbqt":"5ea890939c80b29aa689e5961a4627348021c0685a09f16427c631bf2aaed718","poses.pdbqt":"a811d43552750dbf751fce238cfb2a8c91d4aa0ba204433ae3ca17a9efa7891d","receptor.pdbqt":"6cb9c5ce93106b8a23904dc04849572f3240538f77855840ae8da4a5f46e2da6","stderr.txt":"e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855","stdout.txt":"278dfc16752f4df4ce71e79d801f67c0ac755fb5f54985667bcdc6414828b52e"},
  warhead:{"ketone":46,"oxygen":47,"alpha":48,"methyl":51,"beta":49,"epoxideO":50,"neighbor":41},
  vina:"1.2.7"
};
