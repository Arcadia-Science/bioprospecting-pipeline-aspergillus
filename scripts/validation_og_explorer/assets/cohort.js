'use strict';
// Pure cohort contract/exports: no DOM, network, or scientific recomputation.
(() => {
 const C=globalThis.COHORT_CONTRACT;
 const key=x=>JSON.stringify([x.run,x.og,x.domain]);
 const protein=x=>JSON.stringify([x.run,x.og,x.accession]);
 const check=(ok,message)=>{if(!ok)throw Error('Invalid cohort: '+message);};
 const finite=x=>typeof x==='number'&&Number.isFinite(x);
 const hash=async text=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(text))),n=>n.toString(16).padStart(2,'0')).join('');
 const encoded=x=>encodeURIComponent(x).replace(/[!'()*]/g,c=>'%'+c.charCodeAt(0).toString(16).toUpperCase());
 function validate(c){
  try{
   check(c.kind===C.kind&&c.schema_version===C.schema_version,'unsupported kind or schema version');
   check(['datasets','core','avoid'].every(k=>Array.isArray(c[k])),'collection fields');
   const contexts=new Map(),sequences=new Map();
   for(const d of c.datasets){
    check(!contexts.has(key(d)),'duplicate dataset context');
    const parts=d.run.slice(5).split('/');
    check(d.run.startsWith('s3://')&&parts.length>1&&parts.every(p=>p&&!['.','..'].includes(p))&&!/[?#]/.test(d.run)&&/^[A-Za-z0-9][A-Za-z0-9_.-]*$/.test(parts.at(-1))&&!['auto','latest'].includes(parts.at(-1)),'noncanonical run');
    check(/^OG\d{7}$/.test(d.og)&&/^domain[1-9]\d*(?:_copy[1-9]\d*)?$/.test(d.domain),'invalid OG or domain');
    const p=d.provenance;
    check(/^[a-f0-9]{64}$/.test(p.fingerprint),'missing data fingerprint');
    check(p.property_schema_version===C.property_schema_version,'property schema');
    check(p.score_basis==='z'&&p.score_field==='physchem_peripherality_z','score basis');
    check(p.run_context.run_root===d.run&&p.run_context.run_id===parts.at(-1)&&p.run_context.schema_version===1,'run provenance disagrees');
    for(const name of ['surface_rel_sasa','salt_bridge_cutoff'])check(finite(p[name]),'missing method setting');
    for(const name of ['lower','upper','n_sd','pad_aa'])check(d.length_bounds[name]===null||finite(d.length_bounds[name]),'length bounds');
    for(const scale of ['domain','full'])for(const feature of C.property_keys)for(const name of ['min','max','median'])check(d.summaries[scale][feature][name]===null||finite(d.summaries[scale][feature][name]),'comparison summary');
    check(typeof p.note==='string','provenance note');
    check(finite(p.pipeline_threshold),'pipeline threshold');
    check(JSON.stringify(d.features.map(f=>f.key))===JSON.stringify(C.property_keys),'property definitions');
    check(Array.isArray(d.membership_audit)&&d.summaries&&typeof d.summaries==='object','comparison context');
    check(d.features.every(f=>['label','unit','description'].every(k=>typeof f[k]==='string')),'property labels');
    const records=new Map(),accessions=new Set();
    for(const r of d.records){
     check(!records.has(r.protein_id)&&!accessions.has(r.accession),'duplicate protein');
     check(Number.isInteger(r.start)&&Number.isInteger(r.end)&&r.start>=1&&r.end>=r.start&&r.end<=r.sequence.length,'residue coordinates');
     check(/^[ACDEFGHIKLMNPQRSTVWY]+$/.test(r.sequence),'nonstandard sequence');
     check(['sequence','organism','structure_status','accession','protein_id'].every(k=>typeof r[k]==='string'),'protein text fields');
     const parts=r.protein_id.split('|');
     check(parts.length===4&&parts[0]===r.accession&&parts[1]===d.domain&&parts[3]===`${r.start}-${r.end}`&&r.domain===d.domain,'protein/domain identity');
     check(/^[a-f0-9]{64}$/.test(r.sequence_sha256)&&/^[a-f0-9]{64}$/.test(r.domain_sequence_sha256),'sequence checksum');
     const pk=protein({...d,accession:r.accession});
     check(!sequences.has(pk)||sequences.get(pk)===r.sequence,'conflicting full sequences for one protein');sequences.set(pk,r.sequence);
     check(finite(r.physchem_z)&&typeof r.pipeline_outlier==='boolean'&&r.pipeline_outlier===(r.physchem_z>p.pipeline_threshold),'pipeline flag');
     check(typeof r.full_length_outlier==='boolean','length warning');
     for(const s of ['domain','full'])for(const f of C.property_keys){
      check(r.values[s][f]===null||finite(r.values[s][f]),'property must be finite or null');
      const st=r.stats[s][f]===undefined?{}:r.stats[s][f];check(st&&typeof st==='object'&&!Array.isArray(st),'invalid property statistic');
      for(const k of ['z','percentile'])check(st[k]==null||finite(st[k]),'invalid property statistic');
      check(typeof(st.unusual===undefined?false:st.unusual)==='boolean','property flag');
     }
     records.set(r.protein_id,r);accessions.add(r.accession);
    }
    contexts.set(key(d),{data:d,records});
   }
   check(contexts.size&&contexts.has(key(c.active)),'active dataset absent');
   const avoided=new Set(),selected=new Set();
   for(const a of c.avoid){
    const {data,records}=contexts.get(key(a));
    check(a.data_fingerprint===data.provenance.fingerprint,'stale avoid reference');
    check([...records.values()].some(r=>r.accession===a.accession),'unknown avoided protein');
    check(!avoided.has(protein(a)),'duplicate avoid flag');avoided.add(protein(a));
   }
   for(const a of c.core){
    const {data,records}=contexts.get(key(a)),r=records.get(a.protein_id);
    check(r,'unknown selected protein');check(a.data_fingerprint===data.provenance.fingerprint,'stale selection reference');
    const id=JSON.stringify([key(a),a.protein_id]);check(!selected.has(id),'duplicate selection');selected.add(id);
    check(!avoided.has(protein({...data,accession:r.accession})),'protein is both selected and avoided');
   }
   return c;
  }catch(error){throw Error(error.message.startsWith('Invalid cohort:')?error.message:'Invalid cohort: missing or malformed field');}
 }
 async function verify(c){
  validate(c);
  for(const d of c.datasets)for(const r of d.records){
   check(await hash(r.sequence)===r.sequence_sha256&&await hash(r.sequence.slice(r.start-1,r.end))===r.domain_sequence_sha256,'sequence checksum');
  }
  return c;
 }
 async function create(datasets,core,avoid,active,controls={}){
  const c=structuredClone({kind:C.kind,schema_version:C.schema_version,created_utc:new Date().toISOString(),datasets,core,avoid,active,controls});
  const contexts=new Map(c.datasets.map(d=>[key(d),d]));
  for(const d of c.datasets){
   for(const model of Object.values(d.provenance.models||{}))if(model.path){model.file_name=model.path.split(/[\\/]/).pop();delete model.path;}
   for(const r of d.records){r.sequence_sha256=await hash(r.sequence);r.domain_sequence_sha256=await hash(r.sequence.slice(r.start-1,r.end));}
  }
  for(const ref of [...c.core,...c.avoid])if(!Object.hasOwn(ref,'data_fingerprint'))ref.data_fingerprint=contexts.get(key(ref)).provenance.fingerprint;
  return validate(c);
 }
 function items(c){
  validate(c);
  const contexts=new Map(c.datasets.map(d=>[key(d),d]));
  return c.core.map(a=>{const data=contexts.get(key(a));return {data,record:data.records.find(r=>r.protein_id===a.protein_id)};});
 }
 function rows(c){return items(c).flatMap(({record:r,data:d})=>['domain','full'].flatMap(s=>d.features.map(f=>{
  const st=r.stats[s][f.key]||{};
  return {run:d.run,og:d.og,domain:d.domain,accession:r.accession,protein_id:r.protein_id,organism:r.organism,domain_start:r.start,domain_end:r.end,scale:s,property:f.key,unit:f.unit,value:r.values[s][f.key],percentile:st.percentile??null,z:st.z??null,property_unusual:st.unusual??false,additional_outlier:!r.pipeline_outlier&&!!st.unusual,pipeline_domain_outlier:r.pipeline_outlier,saved_physchem_score:r.physchem_z,score_basis:d.provenance.score_basis,score_field:d.provenance.score_field,pipeline_threshold:d.provenance.pipeline_threshold,full_length:r.sequence.length,full_length_warning:r.full_length_outlier,length_lower:d.length_bounds.lower,length_upper:d.length_bounds.upper,structure_status:r.structure_status,data_fingerprint:d.provenance.fingerprint,sequence_sha256:r.sequence_sha256,domain_sequence_sha256:r.domain_sequence_sha256,cohort_schema_version:c.schema_version};
 })));}
 function csv(rows,columns){
  columns=columns||[...new Set(rows.flatMap(Object.keys))];
  const quote=v=>'"'+String(v??'').replaceAll('"','""')+'"';
  return [columns.map(quote).join(','),...rows.map(r=>columns.map(k=>quote(r[k])).join(','))].join('\r\n')+'\r\n';
 }
 function fasta(c,scale='full'){
  check(['domain','full'].includes(scale),'FASTA scale');const seen=new Set(),entries=[];
  for(const {data:d,record:r} of items(c)){
   const domain=scale==='domain',label=domain?d.domain:'full',id=[r.accession,d.og,label,d.run].map(encoded).join('|');
   if(seen.has(id))continue;seen.add(id);
   const sequence=domain?r.sequence.slice(r.start-1,r.end):r.sequence,organism=r.organism.trim().replace(/\s+/g,' ');
   const detail=domain?`residues=${r.start}-${r.end}`:'full_length',sha=domain?r.domain_sequence_sha256:r.sequence_sha256;
   entries.push(`>${id} ${detail} sha256=${sha} ${organism}`.trimEnd()+'\n'+sequence.match(/.{1,80}/g).join('\n'));
  }
  return entries.join('\n')+(entries.length?'\n':'');
 }
 globalThis.ValidationCohort={create,verify,validate,items,rows,csv,fasta,key};
})();
