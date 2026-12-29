import {importer,previewImage,roles} from './scheme.js';
// Session-only worksheet. Scale is the amount represented by one equivalent.
const blank=()=>({name:'',role:'reactant',kind:'solid',mw:'',equiv:'1',purity:'100',density:'',stock:'',isolated:''});
const sheet={scale:'1',rows:[blank()]};
const kinds={solid:'By mass',liquid:'Neat liquid',stock:'Stock solution',product:'Product'};
const number=x=>{
  const s=String(x).trim();
  if(!/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(s))return false;
  const n=Number(s);
  return n===0?!/[1-9]/.test(s.split(/e/i)[0]):n>=1e-9&&n<=1e9;
};
const valid=x=>number(x)&&+x>0;
const format=x=>x==null?'—':Number(x.toPrecision(6)).toString();

export function amounts(scale,row){
  const result={};
  if(!valid(scale)||!valid(row.equiv))return {error:'Enter positive scale and equivalents'};
  const mmol=scale*row.equiv;
  if(!valid(mmol)) return {error:'Amount out of range'};
  result.mmol=mmol;
  if(row.kind==='stock'){
    if(!valid(row.stock))return {...result,error:'Enter stock molarity'};
    result.ml=mmol/row.stock;
  }else{
    if(!valid(row.mw))return {...result,error:'Enter molar mass'};
    if(!valid(row.purity)||+row.purity>100)return {...result,error:'Purity must be above 0 and at most 100%'};
    const pure=mmol*row.mw;
    if(row.kind==='product'){
      result.mg=pure;
      if(row.isolated!==''){
        if(!number(row.isolated))return {...result,error:'Check isolated mass'};
        result.yieldPct=row.isolated*row.purity/pure;
      }
    }else{
      result.mg=pure*100/row.purity;
      if(row.kind==='liquid'){
        if(!valid(row.density))return {...result,error:'Enter density'};
        result.ml=result.mg/(1000*row.density);
      }
    }
  }
  if(Object.values(result).some(x=>!Number.isFinite(x)))return {error:'Amount out of range'};
  return result;
}

function cell(value){
  const text=String(value??'');
  return '"'+(/^[\s]*[=+@-]/.test(text)?"'":"")+text.replaceAll('"','""')+'"';
}
export function worksheetCSV(state=sheet){
  const rows=[['Name','Form','Scale (mmol/eq)','Equiv','Molar mass (g/mol)','Purity (%)','Density (g/mL)',
    'Stock (mol/L)','Amount (mmol)','Mass to weigh (mg)','Volume (mL)','Theoretical (mg)','Isolated (mg)','Of planned theoretical mass (%)','Check','Role','Formula','SMILES','Input SHA256','Group','RDKit','Suggested equivalents','Source record','Identity review','Warnings','Basis']];
  for(const r of state.rows){
    const v=amounts(state.scale,r),product=r.kind==='product',stock=r.kind==='stock';
    rows.push([r.name,kinds[r.kind],state.scale,r.equiv,stock?'':r.mw,stock?'':r.purity,r.kind==='liquid'?r.density:'',
      stock?r.stock:'',v.mmol,product?'':v.mg,v.ml,product?v.mg:'',product?r.isolated:'',v.yieldPct,
      v.error||(v.yieldPct>100?'Check recovery above 100% of plan':''),roles[r.role],r.formula,r.smiles,r.sha256,r.group,r.rdkit,r.suggested,
      r.record,r.review?'Check identity and stereo':r.sha256?'No source flag':'Manual',
      r.warnings,'Plan']);
  }
  return rows.map(row=>row.map(cell).join(',')).join('\r\n')+'\r\n';
}

const el=(tag,text='',cls='')=>{
  const n=document.createElement(tag);n.textContent=text;n.className=cls;return n;
};
function input(model,key,title,update){
  const control=el('input');
  control.type=key==='name'?'text':'number';
  if(key!=='name'){control.min='0';control.step='any'}
  if(key==='purity')control.max='100';
  control.value=model[key];control.setAttribute('aria-label',title);
  control.oninput=()=>{model[key]=control.value;update()};
  return control;
}

export async function addCompound(item){
  const data=await item.structure();
  const [row]=importedRows(data,0);
  if(Math.abs(Number(row.mw)-item.mw)>.00001)throw Error('Structure mass changed. Review the original file.');
  appendRows([{...row,name:item.name,role:'reactant',equiv:'1'}]);
}

export function importedRows(data,index){
  return data.steps[index].rows.map(r=>({...blank(),...r,mw:String(Number(Number(r.mw).toFixed(6))),
    kind:r.role==='product'?'product':'solid',equiv:r.equiv==null?'':String(r.equiv),
    sha256:data.sha256,group:index+1,warnings:(data.warnings||[]).join(" · "),rdkit:data.rdkit,suggested:r.equiv}));
}

function appendRows(rows){
  if(sheet.rows.length===1&&JSON.stringify(sheet.rows[0])===JSON.stringify(blank()))sheet.rows=rows;
  else sheet.rows.push(...rows);
}

export function renderWorksheet(target,current){
  const upload=importer((data,index)=>{
    appendRows(importedRows(data,index));
    renderWorksheet(target,current);
  });
  const panel=el('section','','panel worksheet');
  const top=el('div','','sheetTop'),scale=el('label','Reaction scale');
  const scroll=el('div','','sheetScroll'),table=el('table'),head=el('thead'),tr=el('tr'),body=el('tbody');
  const refreshers=[];
  const change=()=>refreshers.forEach(fn=>fn());
  const scaleInput=input(sheet,'scale','Reaction scale in mmol',change);
  scale.append(scaleInput,el('span','mmol per equivalent'));top.append(scale);
  if(current){
    const use=el('button','Add '+current.name,'btn');
    use.onclick=async()=>{
      use.disabled=true;
      try{await addCompound(current);if(panel.isConnected)renderWorksheet(target,current)}
      catch(error){use.disabled=false;top.append(el('small',error.message))}
    };
    top.append(use);
  }
  const add=el('button','+ Add row','btn primary');
  add.onclick=()=>{
    sheet.rows.push(blank());renderWorksheet(target,current);
    target.querySelector('tbody tr:last-child input').focus();
  };
  top.append(add);
  for(const t of ['Substance','Role & form','Equiv.','g/mol','Purity %','Details','mmol','Amount',''])tr.append(el('th',t));
  head.append(tr);table.append(head,body);scroll.append(table);
  for(const [i,r] of sheet.rows.entries()){
    const row=el('tr'),num=i+1;
    const td=child=>{const n=el('td');n.append(child);row.append(n);return n};
    const name=input(r,'name','Substance '+num,()=>{});
    name.placeholder='Name';
    const identity=td(name);
    if(r.svg){
      identity.prepend(previewImage(r));
      identity.append(el('small',r.formula+(r.review?' · Check stereo':'')));
    }
    const role=el('select');role.setAttribute('aria-label','Role '+num);
    for(const [key,label] of Object.entries(roles))role.add(new Option(label,key));
    role.value=r.role;
    const kind=el('select');kind.setAttribute('aria-label','Form '+num);
    for(const [key,label] of Object.entries(kinds))kind.add(new Option(label,key));
    kind.value=r.kind;td(role).append(kind);
    const equiv=input(r,'equiv','Equivalents '+num,draw),mw=input(r,'mw','Molar mass '+num,draw),
      purity=input(r,'purity','Purity percent '+num,draw);
    mw.readOnly=!!r.svg;
    if(r.svg)mw.title='Average molar mass from imported structure';
    td(equiv);td(mw);td(purity);
    const aux=td(''),moles=td(''),value=td('');
    const remove=el('button','×');
    remove.setAttribute('aria-label','Remove row '+num);
    remove.onclick=()=>{
      sheet.rows.splice(i,1);
      if(!sheet.rows.length)sheet.rows.push(blank());
      renderWorksheet(target,current);
    };
    td(remove);
    function configure(){
      mw.disabled=purity.disabled=r.kind==='stock';
      mw.value=mw.disabled?'':r.mw;purity.value=purity.disabled?'':r.purity;
      const field={liquid:['density','Density · g/mL'],stock:['stock','Stock · mol/L'],product:['isolated','Isolated · mg']}[r.kind];
      aux.replaceChildren();
      if(field){
        const label=el('label',field[1]);
        label.append(input(r,field[0],field[1]+' '+num,draw));aux.append(label);
      }else aux.textContent='—';
      draw();
    }
    function draw(){
      const v=amounts(sheet.scale,r);
      moles.textContent=format(v.mmol);
      value.replaceChildren();
      if(v.mg!=null)value.append(el('strong',format(v.mg)+' mg'+(r.kind==='product'?' theoretical':'')));
      if(v.ml!=null)value.append(el('strong',v.ml<1?format(v.ml*1000)+' µL':format(v.ml)+' mL'));
      if(v.yieldPct!=null)value.append(el('span',format(v.yieldPct)+'% of plan'));
      if(v.error||v.yieldPct>100)value.append(el('small',v.error||'Check recovery above 100% of plan'));
    }
    kind.onchange=()=>{
      r.kind=kind.value;
      if(r.kind==='product')r.role='product';
      else if(r.role==='product')r.role='reactant';
      role.value=r.role;configure();
    };
    role.onchange=()=>{
      r.role=role.value;
      if(r.role==='product')r.kind='product';
      else if(r.kind==='product')r.kind='solid';
      kind.value=r.kind;configure();
    };
    refreshers.push(draw);configure();body.append(row);
  }
  const notes=el('details');notes.append(el('summary','Units and assumptions'),
    el('p','Set scale to the mmol of your 1-equivalent reference. Imports suggest ratios only for unique elemental balances of the drawn reactants and products. Agents are excluded. Ratios stay editable and do not automatically rebalance after changes. Confirm the limiting reagent yourself.'),
    el('p','Mass in mg equals mmol × g/mol divided by the purity fraction. Neat liquid volume uses density in g/mL. Stock volume in mL equals mmol divided by the stated molarity, which already accounts for concentration.'),
    el('p','For a product, set equivalents to the expected stoichiometric ratio at full conversion. The theoretical mass is for pure product. Percent of plan uses purity-corrected isolated mass. For limiting-reagent yield, use Reconcile in the Mac app. Verify form, units and concentrations before use.'));
  panel.append(top,scroll,notes);
  target.replaceChildren(upload,panel,el('p','Use public or synthetic examples in this workspace. Rows stay in this tab until reload. Export CSV to keep a copy.','evidenceNote'));
}
