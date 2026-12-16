import {evidence as sar} from './sar-data.js';
// Show individual observations rather than averaging publications or solid forms.
const el=(tag,text='',cls='')=>{
  const n=document.createElement(tag);n.textContent=text;n.className=cls;return n;
};
const short=n=>Number(n.toPrecision(4)).toString();
const deg=k=>Number((k-273.15).toFixed(4))+' °C';
const unique=a=>Array.from(new Set(a));
const field=(name,options)=>{
  const box=el('label',name),select=el('select');
  select.setAttribute('aria-label',name);
  for(const [value,label] of options)select.add(new Option(label,value));
  box.append(select);return {box,select};
};
const missing={
  review:'Reference lookup requires a neutral, nonisotopic structure with resolved stereochemistry.',
  no_match:'No exact structure match in the offline library. Solubility and phase changes are unknown.',
  unavailable:'Reference library unavailable. Calculated properties are still available.'
};

export function concentration(row,unit,mass){
  if(unit==='fraction')return row.mole_fraction;
  if(row.mol_per_L_solvent==null)return null;
  return row.mol_per_L_solvent*(unit==='mass'?mass:1);
}

export function observations(rows,solvent,temp){
  return rows.filter(r=>(!solvent||r.solvent===solvent)&&(!temp||r.temperature_K===Number(temp)));
}

function thermal(box,ref){
  const heading=el('h2','Phase changes');
  box.append(heading);
  const line=(name,value,note)=>{
    const card=el('div','','phase');
    card.append(el('span',name),el('strong',value),el('small',note));box.append(card);
  };
  for(const b of ref.boiling)line('Boiling point',b.temperature_C+' °C','Pressure unspecified · Enalos '+b.row);
  if(!ref.boiling.length)line('Boiling point','—','No reference value');
  for(const [field,label] of [['melting_K','Melting point'],['decomposition_K','Decomposition']]){
    const rows=ref.thermal.filter(r=>r[field]!=null);
    if(!rows.length)continue;
    const vals=unique(rows.map(r=>r[field])).sort((a,b)=>a-b);
    line(label,vals.length===1?deg(vals[0]):deg(vals[0]).replace(' °C','')+'–'+deg(vals.at(-1)),
      rows.length+' reported value'+(rows.length===1?'':'s'));
    const detail=el('details');
    detail.append(el('summary',label+' sources'));
    for(const r of rows)detail.append(el('p',[deg(r[field]),r.form,field==='melting_K'?r.method:null,r.doi].filter(Boolean).join(' · ')));
    box.append(detail);
  }
  box.append(el('small','Verify identity, pressure and solid form before lab use.'));
}

function solubility(box,rows,mass,name){
  const solvents=unique(rows.map(r=>r.solvent)).sort();
  box.append(el('h2',name+' · Solubility'));
  if(!rows.length){box.append(el('p','No solvent measurements for this structure.'));return}
  const filters=el('div','','labFilters');
  const solvent=field('Solvent',[['','All solvents'],...solvents.map(s=>[s,s])]);
  const temp=field('Temperature',[]);
  const unit=field('Units',[['fraction','Mole fraction'],['mass','mg/mL solvent'],['molar','mol/L solvent']]);
  filters.append(solvent.box,temp.box,unit.box);
  const counts=el('p'),scroll=el('div','','scroll'),table=el('table'),note=el('small');
  counts.setAttribute('role','status');scroll.append(table);
  box.append(filters,counts,scroll,note);
  function draw(){
    const list=observations(rows,solvent.select.value,temp.select.value);
    const value=r=>concentration(r,unit.select.value,mass);
    list.sort((a,b)=>a.temperature_K-b.temperature_K||(value(b)??-1)-(value(a)??-1));
    counts.textContent=list.length+' of '+rows.length+' measurements · '+solvents.length+' solvents in total';
    const h=el('thead'),tr=el('tr'),body=el('tbody');
    for(const label of ['Solvent','Temp.',unit.select.selectedOptions[0].text,'Conditions and source'])tr.append(el('th',label));
    h.append(tr);
    const peak=Math.max(...list.map(r=>value(r)??0));
    for(const r of list){
      const row=el('tr'),v=value(r),cell=el('td',v==null?'—':short(v),'reading');
      if(peak&&v!=null)cell.style.setProperty('--amount',(100*v/peak)+'%');
      const details=el('details');
      details.append(el('summary',r.form||'Form unspecified'),el('p',[r.type,r.method,
        r.pressure_kPa==null?'Pressure unspecified':r.pressure_kPa+' kPa'].filter(Boolean).join(' · ').replaceAll('_',' ')),el('p',r.doi));
      const info=el('td');info.append(details);
      row.append(el('td',r.solvent),el('td',deg(r.temperature_K)),cell,info);
      body.append(row);
    }
    table.replaceChildren(h,body);scroll.scrollTop=0;
    note.textContent=unit.select.value==='fraction'?'Reported solute mole fraction. Bars compare only the rows shown.':
      'Derived using pure solvent volume. The denominator is solvent volume before mixing. A dash means no conversion was reported.';
  }
  function temperatures(){
    const old=temp.select.value;
    const values=unique(observations(rows,solvent.select.value,'').map(r=>r.temperature_K)).sort((a,b)=>a-b);
    temp.select.replaceChildren(new Option('All temperatures',''),...values.map(v=>new Option(deg(v),String(v))));
    temp.select.value=values.includes(Number(old))?old:solvent.select.value?'':String(values.reduce((a,b)=>Math.abs(a-298.15)<=Math.abs(b-298.15)?a:b));
    draw();
  }
  solvent.select.onchange=temperatures;temp.select.onchange=unit.select.onchange=draw;
  temperatures();
}

export function renderLab(panel,summary,result,report){
  const ref=report.lab_references?.[result.lab_key];
  const mass=result.values.molar_mass_g_mol;
  panel.hidden=false;
  const left=el('div','','panel labBlock'),right=el('div','','panel labBlock');
  panel.replaceChildren(left,right);
  if(ref){
    const jump=el('button',ref.name+' · View lab data','labJump');
    jump.onclick=()=>panel.scrollIntoView({block:'start'});
    summary.append(jump);
    solubility(left,ref.solubility,mass,ref.name);thermal(right,ref);
    const foot=el('p','Krasnov et al. · BigSolDB 2.2 · 10.5281/zenodo.22648301     /     NovaMechanics · Enalos BP · 10.5281/zenodo.14392754     /     CC BY 4.0','labCredit');
    panel.append(foot);
  }else{
    left.append(el('h2','Laboratory reference'),el('p',missing[result.lab_status]||missing.unavailable));
    summary.append(el('p',missing[result.lab_status]||missing.unavailable,'labMissing'));
  }
  const calc=el('div','','labCalc'),label=el('label','Mass (mg)'),amount=el('input'),out=el('output');
  amount.type='number';amount.min='0';amount.step='any';amount.value='10';
  label.append(amount);
  amount.oninput=()=>{out.value=amount.valueAsNumber>0&&mass>0?short(amount.valueAsNumber/mass)+' mmol':'—'};
  calc.append(label,out);amount.oninput();
  right.append(el('h2','Amount of substance'),calc,el('small','Assumes the drawn compound at 100% purity.'));
}
// Fixed evidence snapshot. A later rerun must not silently inherit these checks.
const evidence=[
  {
    title:'Mac · same-engine comparison',status:'Synthetic check',metric:'5',unit:'matching poses',
    text:"A synthetic software check matched all five ranked scores and heavy-atom coordinates. Oxiranyl’s packaged worker and a separate invocation of the same AutoDock Vina 1.2.7 binary produced identical PDBQT bytes. Altering a reported score failed the check. This single artificial case tests reproducibility and parsing only.",
    detail:"PyMOL independently read the 26 saved 1IEP poses. Its coordinate and contact checks did not involve a second search. A PyMOL plugin may use a different engine or preparation method.",
    comparison:"In custom Results, open Run details and comparison. A file comparison can show whether two outputs are identical. Formatting alone can change the bytes. Neither an exact match nor a favorable score establishes binding.",
    sources:[['PyMOL','https://pymol.org/'],['Vina FAQ','https://autodock-vina.readthedocs.io/en/latest/faq.html']]
  },
  {
    title:"CP-17 · PyMOL comparison",
    status:"Reference identity unresolved",
    metric:"0 of 3",
    unit:"saved poses recovered",
    text:"PyMOL 3.1.9 measured 4.22, 4.91 and 5.66 Å on the same saved noncovalent poses. The 44 shared atoms were compared without fitting. A 3 Å translation returned 3 Å. No independent docking was performed.",
    detail:"Free CP-17 has 40 carbons. The threonine residue contributes four. Both the 8P0T model and the X5C dictionary contain 45 carbons. The deposited component also contains one fewer oxygen than the combined inventory under the assumed addition model.",
    comparison:"This discrepancy blocks covalent pose validation. It does not identify the cause of the earlier noncovalent misses. No structure was repaired and no new covalent pose was calculated.",
    sources:[["8P0T", "https://www.rcsb.org/structure/8P0T"], ["X5C dictionary", "https://files.rcsb.org/ligands/download/X5C.cif"], ["Free CP-17", "https://pubchem.ncbi.nlm.nih.gov/compound/135382622"], ["Threonine", "https://pubchem.ncbi.nlm.nih.gov/compound/6288"]]
  },
  {
    title:'Tv20S · CP-17',status:'Pose recovery failed',metric:'0 of 3',unit:'search leaders passed',
    text:'The best-scoring pose missed the 8P0T scaffold by 4.22 Å. The other leaders were 4.91 and 5.66 Å away. The preset criterion required ≤2 Å and no heavy-atom pair below 2 Å in at least two runs.',
    detail:'Free CP-17 was generated independently. The known β5 pocket came from the bound structure. The receptor omitted the catalytic Thr incorporated in X5C. We compared 44 shared atoms without a ligand fit, allowing a phenyl flip. The four edits lack experimental analogue poses. Their scores cannot establish potency or selectivity.',
    comparison:'Miyamoto et al. used AutoDock-GPU with a modified receptor and visual pose selection. We ranked by Vina score. Their qualitative comparison provides no numerical RMSD target. PyMOL independently read the coordinates with less than 0.000013 Å discrepancy. This checks file handling only.',
    sources:[['8P0T','https://www.rcsb.org/structure/8P0T'],['Miyamoto et al.','https://doi.org/10.1128/aac.00893-25'],['Silhan et al.','https://doi.org/10.1038/s41467-024-53022-w']]
  },
  {
    title:'Tv20S · carfilzomib',status:'Covalent pose unverified',metric:'11.96 Å',unit:'top pose · ketone C to O47',
    text:'The five poses came from one noncovalent Vina search. The top score was −9.182 kcal/mol. Pose 2 places the epoxide β carbon just 0.26 Å from the reference nitrogen, a severe overlap.',
    detail:'8P0T contains reacted CP-17. Removing X5C removed catalytic Thr1. We measured distances to its deposited O47 and N53 after ranking. The CP-17 six-membered ring and a seven-membered ring reported for other epoxyketones are distinct models. No carfilzomib product, reaction energy or binding affinity was computed.',
    comparison:'Figure 7b reports Tv20S β5 inhibition by carfilzomib with IC₅₀ of 78.4 ± 17.3 nM. This assay cannot validate a pose. The separate CP-17 control failed pose recovery.',
    sources:[['PubChem','https://pubchem.ncbi.nlm.nih.gov/compound/11556711'],['8P0T','https://www.rcsb.org/structure/8P0T'],['Tv20S assay','https://pmc.ncbi.nlm.nih.gov/articles/PMC11590128/'],['Schrader et al.','https://doi.org/10.1126/science.aaf8993']]
  },
  {
    title:'ABL · imatinib',status:'Control passed',metric:'6 of 6',unit:'top poses recovered',
    text:'All leaders were within 0.297–0.371 Å of the reference and recovered all 21 contact residues. The thresholds were ≤2 Å RMSD and ≥70% contact recall. No heavy-atom pair fell below 2 Å.',
    detail:'This is a favorable 1IEP self-redocking control with a known site, bound starting conformation and rigid receptor. It cannot establish transfer to covalent proteasome inhibitors. The tutorial’s zero distance for its best mode is relative to itself. Oxiranyl used the deposited ligand and four symmetry mappings.',
    comparison:'At exhaustiveness 32 the AutoDock Vina tutorial reports −13.23 kcal/mol. The three saved Vina scores were −13.269, −13.256 and −13.216. The largest absolute difference was 0.039 kcal/mol. These stochastic runs used different seeds. This same-engine comparison checks workflow consistency.',
    sources:[['Vina tutorial, section 5.b','https://autodock-vina.readthedocs.io/en/latest/docking_basic.html'],['1IEP','https://www.rcsb.org/structure/1IEP']]
  },
  {
    title:'Blood–brain barrier',status:'Exploratory',metric:'0.724',unit:'ADMET-AI AUROC',
    text:'On 1,424 filtered B3DB observations, the random forest reached 0.730 and the prevalence baseline 0.500. The 95% scaffold bootstrap intervals overlap for ADMET-AI (0.689–0.756) and the forest (0.698–0.761).',
    detail:'We recalculated AUROC, average precision and Brier loss from the saved predictions using separate ranking arithmetic. ADMET-AI gave 0.724, 0.661 and 0.252. The forest gave 0.730, 0.675 and 0.266. The prevalence baseline gave 0.500, 0.475 and 0.333. No model was refit for this check.',
    comparison:'We used ADMET-AI 2.0.1 BBB_Martins on a filtered B3DB cohort, with a 300-tree Morgan fingerprint forest and a constant baseline. Exact training exposure remains uncertain. The peptide-like subset had only 10 positives and 58 negatives against a minimum of 20 per class. No CP-17 exposure claim is supported.',
    sources:[['ADMET-AI workflow','https://github.com/swansonk14/admet_ai/blob/main/docs/reproduce.md'],['B3DB','https://github.com/theochem/B3DB']]
  },
  {
    title:'Solubility and phase changes',status:'Reference checks',metric:'87,944',unit:'solubility rows checked',
    text:'All retained solubility rows matched BigSolDB 2.2 on solvent, temperature, source DOI, mole fraction and converted concentration. This verifies data transfer. The library provides no solubility prediction for an unseen structure.',
    detail:'The index covers 4,970 distinct structure keys. It includes 3,992 boiling entries and 983 thermal records. Neutral structures with fully specified stereochemistry are eligible. Boiling entries also require a matching supplied InChIKey. Form, purity and pressure still require verification. Converted concentrations use pure solvent volume.',
    comparison:'For methanol, ethanol, toluene and acetonitrile, Enalos values of 64.7, 78.2, 110.6 and 81.6 °C differed from NIST averages by 0.05, 0.15, 0.05 and 0.05 °C. This was a four-solvent spot check subject to rounding, unspecified Enalos pressure and possible shared sources. It does not measure prediction error.',
    sources:[['BigSolDB 2.2','https://doi.org/10.5281/zenodo.22648301'],['Dataset paper','https://doi.org/10.1038/s41597-025-05559-8'],['Enalos BP','https://doi.org/10.5281/zenodo.14392754'],['NIST methanol','https://webbook.nist.gov/cgi/cbook.cgi?ID=C67561&Mask=4'],['NIST ethanol','https://webbook.nist.gov/cgi/cbook.cgi?ID=C64175&Mask=4'],['NIST toluene','https://webbook.nist.gov/cgi/cbook.cgi?ID=C108883&Mask=4'],['NIST acetonitrile','https://webbook.nist.gov/cgi/cbook.cgi?ID=C75058&Mask=4']]
  },
  {
    title:'SAR and proteasome selectivity',status:'Assay audit',metric:sar.matched+' / '+sar.endpoints[1].numeric,unit:'numeric ratios reproduced',
    text:'Of 20 rows in Miyamoto et al. Table 1, 19 report Tv20S β5 IC50 values. All 18 numeric human c20S / Tv20S β5 ratios agree within 0.01 using the displayed means. Compound 75 has a published lower bound. Compound 104 has no calculable ratio.',
    detail:'The table header and footnote specify human over Tv. The Figure 5 caption reverses that direction. The table arithmetic supports the former. Different substrates and activation conditions limit these comparisons. The 373-compound cellular screen measures growth inhibition and cannot replace enzyme measurements.',
    comparison:'Model withheld. The extraction has no verified stereochemical series or independent holdout and falls below the required 60 development and 20 test structures. No model was fitted to these data. CP-17 appears in a separate experiment and the docking edits have no assay labels here.',
    sources:[['Miyamoto et al. · Table 1',sar.sources[0].link],['Separate CP-17 assay','https://pmc.ncbi.nlm.nih.gov/articles/PMC11590128/']]
  },
  {
    title:'Host-cell cytotoxicity',status:'Model withheld',metric:String(sar.endpoints[2].numeric),unit:'inhibitors with measured CC50',
    text:'Van Truong et al. Table 1 reports HEK293T viability after 48 h. Four inhibitors have numerical CC50 values. Two assay controls are displayed separately, one as a lower bound. This panel does not measure CP-17.',
    detail:'One cell line, one publication and no independent test series. No CC50 fit, uncertainty calibration or accuracy estimate was possible. Neither GI50 nor a protein docking score substitutes for host-cell viability.',
    comparison:'Custom public panels undergo separate structure, protocol, series and source checks. Model estimates are withheld if evidence, negative controls, error, interval or domain checks fail. Session outputs never change this fixed assessment.',
    sources:[['Van Truong et al. · Table 1',sar.sources[1].link],['Separate HeLa context','https://pmc.ncbi.nlm.nih.gov/articles/PMC6811414/']]
  },
  {
    title:'SAR validation protocol',status:'Software checks only',metric:'0',unit:'qualified published panels',
    text:'The custom evaluator separates IC50, log selectivity and cell-specific CC50. It compares a five-neighbor fingerprint model with the training median using grouped development folds and a separate publication holdout.',
    detail:'MoleculeNet uses scaffold splits on selected tasks. Oxiranyl also checks parent structures, series, independent publications and fingerprint overlap. Its endpoint and domain checks follow OECD principles. The studies do not share test sets or labels, so their numerical performance cannot be compared.',
    comparison:'A synthetic feature test passed the signal control and withheld predictions for shuffled labels. No real-world accuracy follows from this. Custom JSON reports include group errors, bootstrap MAE intervals and coverage when those stages run.',
    sources:[['MoleculeNet','https://doi.org/10.1039/C7SC02664A'],['OECD assessment framework','https://doi.org/10.1787/bbdac345-en']]
  },
  {
    title:'Custom study paths',status:'Software checks',metric:'2',unit:'protein models read',
    text:'8P0T and 9RKZ each contained 28 chains. The viewer retained 47,550 and 48,726 protein heavy atoms respectively. No new human docking was performed.',
    detail:'One external-input workflow check used the fixed public 1IEP coordinate model, prepared receptor and imatinib ligand. It returned four poses. One caffeine input returned a BBB_Martins score of 0.982. Neither single example tests prediction accuracy.',
    comparison:'For a custom study, verify the fitted coordinates, omitted components, receptor preparation and box. Study results are exploratory and have no independent sign-off.',
    sources:[['8P0T','https://www.rcsb.org/structure/8P0T'],['9RKZ','https://www.rcsb.org/structure/9RKZ'],['1IEP','https://www.rcsb.org/structure/1IEP']]
  }
];
const evidenceNote='16 December 2026 · Independent review pending. The biological controls below are saved results from 15 December.';
const recordIds='SAR input '+sar.inputSHA256.slice(0,12)+' · Protocol '+sar.protocolSHA256.slice(0,12)+' · 1IEP run 20261215T223350066469Z · BBB run 20261215T211200621528Z · Tv20S runs tv-run-3 and cfz-1 · Library dc5a47f97150. Recheck with python -m benchmarks.check_evidence and node --test tests/*.test.mjs using the pinned public inputs.';
export function evidenceMarkdown(){
  return ['# Oxiranyl validation summary',evidenceNote,...evidence.flatMap(e=>[
    '## '+e.title,'**'+e.status+'** · '+e.metric+' '+e.unit,e.text,e.detail,e.comparison,
    e.sources.map(([title,url])=>'['+title+']('+url+')').join(' · ')
  ]).filter(Boolean),'## Evidence record',recordIds].join('\n\n')+'\n';
}
export function renderEvidence(target){
  const grid=el('div','','evidenceGrid');
  for(const e of evidence){
    const item=el('article','','panel evidenceItem');
    const headline=el('div','','evidenceHead');
    headline.append(el('h2',e.title),el('span',e.status));
    const metric=el('div','','evidenceMetric');
    metric.append(el('strong',e.metric),el('span',e.unit));
    const detail=el('details');
    detail.append(el('summary','Methods and limits'),el('p',e.detail),el('p',e.comparison));
    for(const [name,url] of e.sources){
      const link=el('a',name);link.href=url;link.target='_blank';link.rel='noreferrer noopener';
      detail.append(link);
    }
    item.append(headline,metric,el('p',e.text),detail);grid.append(item);
  }
  target.replaceChildren(grid,el('p',recordIds,'evidenceNote'));
}
