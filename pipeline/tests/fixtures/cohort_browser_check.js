(async()=>{
 const assert=(ok,message)=>{if(!ok)throw Error(message);};
 const wait=async test=>{for(let i=0;i<500;i++){if(test())return;await new Promise(r=>setTimeout(r,30));}throw Error('Timed out waiting for explorer');};
 const result=document.createElement('pre');result.id='cohort-test-result';
 try{
  await wait(()=>window.EXPLORER_READY);
  $('protein').value=D.records[0].protein_id;$('protein').dispatchEvent(new Event('change'));$('add').click();await wait(()=>cohort.size===1&&!busy);
  $('domain').value='domain1_copy2';await loadDomain();await toggle(D.records[0]);
  await toggleAvoid(D.records[1]);
  assert(cohort.size===2&&avoidFlags.size===1,'selection/avoid setup');
  const downloads={};download=(text,name)=>{downloads[name]=text;};
  await exportCohort('json');await exportCohort('csv');await exportCohort('fasta');
  const saved=JSON.parse(downloads['validation_cohort.json']);
  assert(saved.core.length===2&&saved.avoid.length===1,'JSON export membership');
  assert(saved.datasets.every(d=>d.records.length===7),'background cohort preserved');
  assert(downloads['selected_full_proteins.fasta'].split('>').length===2,'full FASTA deduplicated');
  assert(ValidationCohort.fasta(saved,'domain').split('>').length===3,'domain FASTA preserves copies');
  await clearCurrent();assert(cohort.size===0,'clear before import');
  const openFile=async value=>{const dt=new DataTransfer();dt.items.add(new File([JSON.stringify(value)],'cohort.json',{type:'application/json'}));$('cohort-file').files=dt.files;await $('cohort-file').onchange();};
  await openFile(saved);
  assert(cohort.size===2&&avoidFlags.size===1,'file input restores selection and avoid flags');
  assert($('selection-count').textContent.includes('Core: 1 proteins'),'restored selection visible');
  const corrupt=structuredClone(saved);corrupt.datasets[0].records[0].sequence='A'.repeat(corrupt.datasets[0].records[0].sequence.length);
  await openFile(corrupt);
  assert($('status').textContent.includes('Invalid cohort:')&&cohort.size===2,'failed import is atomic');
  const changed=structuredClone(D);changed.provenance.fingerprint='f'.repeat(64);
  let refused=false;$('explorer').hidden=true;try{await install(changed);}catch(e){refused=e.message.includes('dataset has changed');}
  assert(refused&&cohort.size===2&&!$('explorer').hidden,'stale context keeps prior selection controls accessible');
  const other=structuredClone(saved.datasets[0]);other.run='s3://other/run-2';other.provenance.run_context={run_id:'run-2',run_root:other.run,schema_version:1,resolved_from:'explicit'};
  const multi=await ValidationCohort.create([...saved.datasets,other],[...saved.core,{run:other.run,og:other.og,domain:other.domain,protein_id:other.records[0].protein_id}],saved.avoid,saved.active);
  await openFile(multi);
  assert($('offline-og').options.length===2,'same OG in distinct runs remains navigable');
  $('offline-og').value=JSON.stringify([other.run,other.og]);$('offline-og').onchange();await wait(()=>!busy&&D.run===other.run);
  assert(D.provenance.run_context.run_id==='run-2','family menu switches run as well as OG');
  await snapshot();
  const exported=downloads['validation_og_explorer.html'];
  assert(exported,'HTML downloaded');
  const doc=new DOMParser().parseFromString(exported,'text/html');
  assert(!doc.getElementById('cohort-code').hasAttribute('src'),'HTML embeds cohort runtime');
  const reopened=JSON.parse(doc.getElementById('initial-data').textContent);
  assert(reopened.core.length===3&&reopened.datasets.length===3,'HTML preserves all cohort contexts');
  await exportCohort('json');
  assert(JSON.parse(downloads['validation_cohort.json']).core.length===1,'current OG/run export scope');
  $('export-scope').value='all';await exportCohort('json');
  assert(JSON.parse(downloads['validation_cohort.json']).core.length===3,'all-run export scope');
  result.textContent=JSON.stringify({ok:true,core:cohort.size,avoid:avoidFlags.size});
 }catch(e){result.textContent=JSON.stringify({ok:false,error:e.stack,status:$('status').textContent});}
 document.body.append(result);
})();
