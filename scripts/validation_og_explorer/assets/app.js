'use strict';
const $=id=>document.getElementById(id), esc=v=>String(v??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const coefficient=v=>v===0?'0':Number(v.toPrecision(4)).toString();
const fmt=v=>typeof v==='number'&&Number.isFinite(v)?v.toLocaleString('en-US',{maximumFractionDigits:4}):'Unavailable';
const config=window.EXPLORER_CONFIG, initial=JSON.parse($('initial-data').textContent);
let offlineDatasets=initial?.datasets||[];
const loadedDatasets=new Map(offlineDatasets.map(d=>[ValidationCohort.key(d),d]));
const css=getComputedStyle(document.documentElement),token=(name,fallback)=>css.getPropertyValue('--'+name).trim()||fallback;
const THEME={card:token('card','#fff'),ink:token('ink','#09090A'),soft:token('ink-soft','#43413F'),line:token('line','#EBEDE8'),font:token('sans','Arial, sans-serif'),regression:token('mark_struct','#5088C5'),orangeStroke:token('amber-text','#8A4B2F')};
const DRAGON=token('avoid','#C85152'),LIME='#84cc16',GRAY=token('ink-faint','#6E6763'),ORANGE=token('amber','#F28360');
const PATHS={pipeline:'M2 2H12V12H2Z',length:'M7 2L12 12H2Z',additional:'M7 2L12 7L7 12L2 7Z'};
const LABELS={pipeline:'Pipeline domain outlier',length:'Full-protein length warning',additional:'Additional outlier in this view'};
let D=null,F={},busy=false,renderSerial=0;
const cohort=new Map(),avoidFlags=new Map();
const rowKey=(r,d=D)=>JSON.stringify([d.run,d.og,d.domain,r.protein_id]);
const selected=r=>cohort.has(rowKey(r));
const avoidKey=(r,d=D)=>JSON.stringify([d.run,d.og,r.accession]);
const avoided=(r,d=D)=>avoidFlags.has(avoidKey(r,d));
const stat=(r,f,s)=>r.stats[s][f]||{};
const valid=v=>typeof v==='number'&&Number.isFinite(v);
const flags=(r,axes)=>[r.pipeline_outlier?'pipeline':'',r.full_length_outlier?'length':'',!r.pipeline_outlier&&axes.some(([f,s])=>stat(r,f,s).unusual)?'additional':''].filter(Boolean);
// Pure comparison helpers (also exercised independently in Node tests).
function midPercentiles(values){
 const sorted=values.map((value,index)=>({value,index})).sort((a,b)=>a.value-b.value),result=Array(values.length);
 for(let i=0;i<sorted.length;){let j=i+1;while(j<sorted.length&&sorted[j].value===sorted[i].value)j++;
  const percentile=sorted.length>1?100*(i+j-1)/2/(sorted.length-1):50;
  for(let k=i;k<j;k++)result[sorted[k].index]=percentile;i=j;
 }
 return result;
}
function compareRanks(pairs,tail=10){
 const rows=pairs.filter(p=>Number.isFinite(p.domain)&&Number.isFinite(p.full));
 const dx=midPercentiles(rows.map(p=>p.domain)),fy=midPercentiles(rows.map(p=>p.full));
 const region=p=>p<=tail?'low':p>=100-tail?'high':'middle';
 const entries=rows.map((p,i)=>({...p,domainPercentile:dx[i],fullPercentile:fy[i],shift:fy[i]-dx[i],domainTail:region(dx[i]),fullTail:region(fy[i]),inTail:region(dx[i])!=='middle'||region(fy[i])!=='middle',flip:region(dx[i])!=='middle'&&region(fy[i])!=='middle'&&region(dx[i])!==region(fy[i])}));
 const retention=side=>{const from=entries.filter(p=>p.domainTail===side);return {total:from.length,kept:from.filter(p=>p.fullTail===side).length};};
 let concordant=0,discordant=0,tiedDomain=0,tiedFull=0;
 for(let i=0;i<entries.length;i++)for(let j=i+1;j<entries.length;j++){
  const a=entries[i],b=entries[j],x=Math.sign(a.domain-b.domain),y=Math.sign(a.full-b.full),weight=(a.inTail?5:1)+(b.inTail?5:1);
  if(!x&&!y)continue;if(!x)tiedDomain+=weight;else if(!y)tiedFull+=weight;else if(x===y)concordant+=weight;else discordant+=weight;
 }
 const ordered=concordant+discordant,denominator=Math.sqrt((ordered+tiedDomain)*(ordered+tiedFull));
 return {entries,low:retention('low'),high:retention('high'),flips:entries.filter(p=>p.flip).length,tau:denominator?(concordant-discordant)/denominator:null};
}
function linearFit(pairs){
 const rows=pairs.filter(p=>Number.isFinite(p.x)&&Number.isFinite(p.y)),n=rows.length;
 if(n<2)return {n,reason:'At least two paired values are needed.'};
 const meanX=rows.reduce((sum,p)=>sum+p.x,0)/n,meanY=rows.reduce((sum,p)=>sum+p.y,0)/n;
 let xx=0,yy=0,xy=0;
 for(const p of rows){const x=p.x-meanX,y=p.y-meanY;xx+=x*x;yy+=y*y;xy+=x*y;}
 if(xx===0)return {n,reason:'X is constant; a slope cannot be estimated.'};
 const slope=xy/xx,intercept=meanY-slope*meanX,minX=Math.min(...rows.map(p=>p.x)),maxX=Math.max(...rows.map(p=>p.x));
 return {n,slope,intercept,r2:yy===0?null:Math.min(1,Math.max(0,xy*xy/(xx*yy))),minX,maxX,minY:meanY+slope*(minX-meanX),maxY:meanY+slope*(maxX-meanX)};
}
// End pure comparison helpers.
function renderRanks(){
 const feature=$('feature').value,tail=Number($('rank-tail').value);
 const summary=compareRanks(D.records.map(r=>({record:r,domain:r.values.domain[feature],full:r.values.full[feature]})),tail);
 $('rank-context').textContent=`${F[feature].label} · ${summary.entries.length}/${D.records.length} proteins have values on both scales. Percentiles use this paired group; exact ties share ranks.`;
 if(summary.entries.length<2){$('rank-metrics').textContent='At least two paired proteins are needed.';$('rank-movers').replaceChildren();return;}
 const retained=side=>side.total?`${side.kept}/${side.total} (${Math.round(100*side.kept/side.total)}%)`:'No proteins in tail';
 $('rank-metrics').innerHTML=`<span>Low tail retained<strong>${retained(summary.low)}</strong></span><span>High tail retained<strong>${retained(summary.high)}</strong></span><span>Opposite-tail flips<strong>${summary.flips}</strong></span><span>Tail-weighted agreement (τ)<strong>${summary.tau===null?'Undefined':summary.tau.toFixed(2)}</strong></span>`;
 const movers=summary.entries.filter(p=>p.inTail&&p.shift!==0).sort((a,b)=>Math.abs(b.shift)-Math.abs(a.shift)||a.record.accession.localeCompare(b.record.accession)).slice(0,5);
 $('rank-movers').innerHTML=movers.length?`<p class="muted">Largest percentile shifts among tail proteins (up to five). Positive = higher-ranked in the full protein.</p><table><thead><tr><th scope="col">Protein</th><th scope="col">Domain value · percentile</th><th scope="col">Full value · percentile</th><th scope="col">Shift</th><th scope="col">Tail change</th><th scope="col">Avoid core set</th></tr></thead><tbody>${movers.map(p=>`<tr><td>${marker(flags(p.record,[[feature,'domain'],[feature,'full']]),selected(p.record),avoided(p.record))}${esc(p.record.accession)}<small>${esc(p.record.organism)}</small></td><td title="Exact value: ${p.domain}">${fmt(p.domain)} · ${p.domainPercentile.toFixed(1)}%</td><td title="Exact value: ${p.full}">${fmt(p.full)} · ${p.fullPercentile.toFixed(1)}%</td><td>${p.shift>0?'+':''}${p.shift.toFixed(1)} pp</td><td>${p.domainTail} → ${p.fullTail}${p.flip?' (flip)':''}</td><td><button data-rank-avoid="${esc(p.record.protein_id)}">${avoided(p.record)?'Clear flag':'Flag to avoid'}</button></td></tr>`).join('')}</tbody></table>`:'<p class="muted">No percentile shifts among tail proteins.</p>';
}
function marker(kinds,chosen=false,avoid=false){
 const highlight=avoid?DRAGON:LIME,paint=avoid?DRAGON:GRAY,marked=chosen||avoid;
 const w=kinds.length?kinds.length*16+8:22;
 let body='';
 if(!kinds.length)body=`<circle cx="11" cy="12" r="5" fill="${paint}" stroke="${marked?highlight:THEME.card}" stroke-width="${marked?3:.5}"/>`;
 else{
  if(chosen&&!avoid)body+=`<rect x="1" y="2" width="${kinds.length*16+4}" height="20" rx="4" fill="#f7fee7" stroke="${LIME}" stroke-width="3"/>`;
  if(kinds.length>1)body+=`<rect x="3" y="4" width="${kinds.length*16}" height="16" rx="3" fill="${THEME.card}" stroke="${avoid?DRAGON:GRAY}" stroke-width="${avoid?3:1}"/>`;
  body+=kinds.map((k,i)=>`<path d="${PATHS[k]}" transform="translate(${4+16*i},5)" fill="${k==='additional'?ORANGE:paint}" stroke="${avoid?DRAGON:k==='additional'?THEME.orangeStroke:paint}" stroke-width="${avoid&&kinds.length===1?3:1.4}" stroke-linejoin="round"/>`).join('');
 }
 return `<svg xmlns="http://www.w3.org/2000/svg" class="marker" width="${w}" height="24" viewBox="0 0 ${w} 24" role="img" aria-label="${esc(kinds.map(k=>LABELS[k]).join('; ')||'Protein')}${avoid?'; flagged to avoid core':chosen?'; core selected':''}">${body}</svg>`;
}
function legend(){return `<span>${marker(['pipeline'])}Pipeline domain outlier</span><span>${marker(['additional'])}Additional ≥2 SD outlier</span><span>${marker(['length'])}Length warning</span><span>${marker([],true)}Core selected</span><span>${marker([],false,true)}Flagged to avoid core</span><span>Box = combined flags for one protein</span>`;}
function status(message,error=false){$('status').textContent=message;$('status').classList.toggle('error',error);}
function setBusy(value){busy=value;for(const id of ['open','domain','run','og','offline-og','open-cohort'])$(id).disabled=value||((config.local||config.offline)&&id==='run')||(config.offline&&id==='og')||(config.offline&&!offlineDatasets.length&&['open','domain'].includes(id));}
async function job(request){
 if(config.offline){
  const pool=offlineDatasets.length?offlineDatasets:(initial?.data?[initial.data]:[]),matches=pool.filter(d=>d.run===request.run&&d.og===request.og);
  if(!matches.length)throw Error('This OG is not included in this offline file.');
  if(request.domain){const data=matches.find(d=>d.domain===request.domain);if(!data)throw Error('This domain is not included in this offline file.');return data;}
  return {run:request.run,og:request.og,domains:matches.map(d=>({id:d.domain,eligible:d.records.length})),message:''};
 }

 const response=await fetch('/api/jobs',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(request)});
 const started=await response.json();if(!response.ok)throw Error(started.error||'Unable to start');
 for(;;){const response=await fetch('/api/jobs/'+started.job);const result=await response.json();if(!response.ok)throw Error(result.error||'Unable to read job');status(result.message);if(result.status==='complete')return result.result;if(result.status==='error')throw Error(result.message);await new Promise(resolve=>setTimeout(resolve,700));}
}
async function openOG(event){
 event?.preventDefault();if(busy)return;setBusy(true);$('explorer').hidden=true;$('domain-control').hidden=true;
 try{
  const catalog=await job({run:$('run').value.trim(),og:$('og').value.trim().toUpperCase()});
  $('run').value=catalog.run;$('og').value=catalog.og;
  $('domain').innerHTML=catalog.domains.map(d=>`<option value="${esc(d.id)}">${esc(d.id)} · ${d.eligible} scored proteins</option>`).join('');
  $('domain-control').hidden=!catalog.domains.length;
  if(catalog.domains.length){const first=catalog.domains.find(d=>d.eligible)||catalog.domains[0];$('domain').value=first.id;await loadDomain();}
  else status(catalog.message);
 }catch(error){status(error.message,true);}finally{setBusy(false);}
}
async function loadDomain(){
 $('explorer').hidden=true;
 const data=await job({run:$('run').value,og:$('og').value,domain:$('domain').value});await install(data);
}
async function install(data){
 const key=ValidationCohort.key(data),previous=loadedDatasets.get(key);
 const referenced=[...cohort.values()].some(item=>ValidationCohort.key(item.data)===key)||[...avoidFlags.values()].some(item=>ValidationCohort.key(item)===key);
 if(previous&&referenced&&previous.provenance.fingerprint!==data.provenance.fingerprint){$('explorer').hidden=false;throw Error('This dataset has changed. Save your cohort, then clear its selections and avoid flags before loading the new data.');}
 loadedDatasets.set(key,data);
 D=data;F=Object.fromEntries(D.features.map(f=>[f.key,f]));
 for(const [id,defaultValue] of [['feature','gravy_kyte_doolittle'],['x-feature','gravy_kyte_doolittle'],['y-feature','isoelectric_point']]){
  const prior=$(id).value;$(id).innerHTML=D.features.map(f=>`<option value="${f.key}">${esc(f.label)} · ${esc(f.unit)}</option>`).join('');$(id).value=F[prior]?prior:defaultValue;
 }
 $('heading').textContent=D.og+' · '+D.domain+' · '+D.run.split('/').pop();
 $('eligibility').textContent=`${D.records.length} eligible proteins of ${D.membership_audit.length} full-sequence members. Both scopes use the proteins with finite saved physicochemical scores for this exact domain or copy.`;
 $('main-legend').innerHTML=legend();document.querySelectorAll('[data-legend]').forEach(el=>el.innerHTML=legend());
 $('protein').innerHTML='<option value="">Choose a protein…</option>'+D.records.slice().sort((a,b)=>a.accession.localeCompare(b.accession)).map(r=>`<option value="${esc(r.protein_id)}">${esc(r.accession)} · ${esc(r.organism)}</option>`).join('');
 const matched=D.records.filter(r=>r.structure_status.startsWith('Matched')).length;
 $('quality').textContent=`${matched}/${D.records.length} proteins have usable full models for new structure-derived values. Saved domain measurements remain available where recorded. Missing values are omitted from each plot, not treated as zero.`;
 $('methods').textContent=`Domain measurements and scores are read from the saved run. Pipeline flag: score > ${D.provenance.pipeline_threshold}. Full-length warning: outside cohort mean ± (${D.length_bounds.n_sd} sample SD + ${D.length_bounds.pad_aa} residues). Surface exposure uses the intact model and relative SASA ≥${D.provenance.surface_rel_sasa}; salt-bridge cutoff ${D.provenance.salt_bridge_cutoff} Å, including cross-domain contacts. New empty surface averages are undefined. Z-scores use population SD; percentiles use tied midranks. Missing values are not imputed. Full-protein statistics are specific to this domain's eligible cohort. ${D.provenance.note}`;
 $('provenance').textContent=JSON.stringify(D.provenance,null,2);$('explorer').hidden=false;
 status(D.records.length?'Ready · '+D.og+' / '+D.domain:'No eligible scored proteins for this domain. No outlier calls or comparison values were inferred.');
 await render();
}
function toggle(r){
 const key=rowKey(r);if(cohort.has(key))cohort.delete(key);
 else if(avoided(r)){status(`${r.accession} is flagged to avoid the core set. Clear its avoid flag before selecting it.`);return;}
 else cohort.set(key,{record:r,data:D});return render();
}
function toggleAvoid(r){
 const key=avoidKey(r);
 if(avoidFlags.has(key))avoidFlags.delete(key);
 else{
  const feature=$('feature').value,comparison=compareRanks(D.records.map(record=>({record,domain:record.values.domain[feature],full:record.values.full[feature]})),Number($('rank-tail').value));
  const movement=comparison.entries.find(p=>p.record.protein_id===r.protein_id);
  avoidFlags.set(key,{run:D.run,og:D.og,accession:r.accession,organism:r.organism,domain:D.domain,property:feature,property_label:F[feature].label,domain_value:movement?.domain??null,full_value:movement?.full??null,domain_percentile:movement?.domainPercentile??null,full_percentile:movement?.fullPercentile??null,shift_pp:movement?.shift??null,reason:'Manually flagged after reviewing domain/full-protein rank change'});
  for(const [chosen,item] of cohort)if(avoidKey(item.record,item.data)===key)cohort.delete(chosen);
 }
 return render();
}
function clearCurrent(){for(const [key,item] of cohort)if(item.data.run===D.run&&item.data.og===D.og)cohort.delete(key);return render();}
function exportRows(){return [...cohort.values()].filter(item=>!avoided(item.record,item.data)).filter(item=>$('export-scope').value==='all'||(item.data.run===D.run&&item.data.og===D.og));}
function renderCohort(){
 const current=[...cohort.values()].filter(item=>item.data.run===D.run&&item.data.og===D.og),unique=new Set(current.map(item=>item.record.accession));
 const currentAvoid=[...avoidFlags.values()].filter(item=>item.run===D.run&&item.og===D.og);
 $('selection-count').textContent=`Core: ${unique.size} proteins in ${D.og} · Avoid: ${currentAvoid.length} · ${cohort.size} core domain selections total`;
 $('clear-og').disabled=$('clear-plot').disabled=!current.length;
 $('cohort').innerHTML=cohort.size?[...cohort.entries()].map(([key,item])=>`<span class="chip" title="${esc(item.data.run)}">${esc(item.data.run.split('/').pop())} · ${esc(item.data.og)} / ${esc(item.data.domain)} · ${esc(item.record.accession)} <button data-remove="${esc(key)}" aria-label="Remove ${esc(item.record.accession)}">×</button></span>`).join(''):'<p class="muted">No proteins selected. Right-click a point or use the dropdown.</p>';
 const r=D.records.find(r=>r.protein_id===$('protein').value);$('add').disabled=!r||selected(r)||avoided(r);
 $('add').textContent=r&&avoided(r)?'Flagged to avoid':'Add protein';
 $('avoid-list').hidden=!avoidFlags.size;
 $('avoid-members').innerHTML=[...avoidFlags.entries()].map(([key,item])=>`<span class="chip avoid-chip" title="${esc(item.run+' · '+item.domain+' · '+item.property_label+' · shift '+fmt(item.shift_pp)+' pp')}">${esc(item.og)} · ${esc(item.accession)} <button data-clear-avoid="${esc(key)}">Clear flag</button></span>`).join('');
 $('export-avoid').disabled=!avoidFlags.size;
 document.querySelectorAll('[data-export]').forEach(b=>b.disabled=!exportRows().length);
}
function spotlight(id,index){
 const el=$(id),r=el._records[index];if(!r)return;
 const kinds=flags(r,el._axes),values=el._axes.map(([f,s])=>`${s==='domain'?'Domain':'Full protein'} · ${esc(F[f].label)}: <strong>${fmt(r.values[s][f])}</strong> ${esc(F[f].unit)} · percentile ${fmt(stat(r,f,s).percentile)} · z ${fmt(stat(r,f,s).z)}`).join('<br>');
 $('spotlight-'+id).innerHTML=`${marker(kinds,selected(r),avoided(r))}<strong>${esc(r.accession)}</strong> · ${esc(r.organism)} · ${avoided(r)?'Flagged to avoid core':selected(r)?'Core selected':'Not selected'}<br>${values}<br>Pipeline domain outlier: ${r.pipeline_outlier?'yes':'no'} · saved score ${fmt(r.physchem_z)}<br>Full length: ${r.sequence.length} aa · warning interval ${fmt(D.length_bounds.lower)}–${fmt(D.length_bounds.upper)} aa<br>${esc(r.structure_status)}`;
}
function overlays(id){
 const el=$(id),svg=el.querySelector('svg.main-svg'),l=el._fullLayout;if(!svg||!l)return;
 svg.querySelector('.protein-overlay')?.remove();
 const ns='http://www.w3.org/2000/svg',layer=document.createElementNS(ns,'g');layer.classList.add('protein-overlay');svg.appendChild(layer);
 el._records.forEach((r,i)=>{const kinds=flags(r,el._axes);if(!kinds.length)return;const x=l.xaxis.d2p(el.data[0].x[i]),y=l.yaxis.d2p(el.data[0].y[i]);if(!Number.isFinite(x)||!Number.isFinite(y)||x<0||y<0||x>l.xaxis._length||y>l.yaxis._length)return;
  const glyph=new DOMParser().parseFromString(marker(kinds,selected(r),avoided(r)),'image/svg+xml').documentElement;
  const g=document.createElementNS(ns,'g');g.classList.add('protein-point');g.dataset.index=i;g.setAttribute('transform',`translate(${l.xaxis._offset+x-(kinds.length*16+8)/2},${l.yaxis._offset+y-12})`);g.style.pointerEvents='bounding-box';
  for(const child of [...glyph.children])g.appendChild(document.importNode(child,true));
  g.onpointerenter=()=>spotlight(id,i);layer.appendChild(g);
 });
}
async function plot(id,rs,axes,distribution=false){
 const el=$(id);el._records=rs;el._axes=axes;
 const [xf,xs]=axes[0],[yf,ys]=axes[1]||axes[0];
 const jitter=r=>([...r.accession].reduce((a,c)=>a+c.charCodeAt(0),0)%23)/22*.24+.53;
 const traces=[{type:'scatter',mode:'markers',x:rs.map(r=>r.values[xs][xf]),y:rs.map(r=>distribution?jitter(r):r.values[ys][yf]),hoverinfo:'none',customdata:rs.map(r=>r.accession),marker:{size:10,color:rs.map(r=>avoided(r)?DRAGON:GRAY),opacity:rs.map(r=>flags(r,axes).length?0:1),line:{color:rs.map(r=>avoided(r)?DRAGON:selected(r)?LIME:THEME.card),width:rs.map(r=>selected(r)||avoided(r)?3:.5)}}}];
 if(distribution)traces.push({type:'box',orientation:'h',x:rs.map(r=>r.values[xs][xf]),y:rs.map(()=>0),boxpoints:false,width:.35,hoverinfo:'skip',fillcolor:THEME.line,line:{color:GRAY}});
 let fit=null;
 if(!distribution){
  fit=linearFit(rs.map(r=>({x:r.values[xs][xf],y:r.values[ys][yf]})));
  $('regression-summary').classList.toggle('has-fit',!fit.reason);
  $('regression-summary').textContent=fit.reason?`Linear regression unavailable · n=${fit.n}. ${fit.reason}`:`Linear fit (Y on X): y = ${coefficient(fit.slope)}x ${fit.intercept<0?'−':'+'} ${coefficient(Math.abs(fit.intercept))} · R² = ${fit.r2===null?'undefined (Y constant)':fit.r2.toFixed(3)} · n=${fit.n}. All plotted proteins; descriptive OLS with an intercept.`;
 }
 const label=(f,s)=>(s==='domain'?'Domain':'Full protein')+' · '+F[f].label+' ('+F[f].unit+')';
 $('spotlight-'+id).textContent='Hover a point to see its properties and matching symbols here. Right-click it to select or deselect.';
 await Plotly.react(el,traces,{uirevision:JSON.stringify([D.run,D.og,D.domain,axes]),...(distribution?{height:310}:{width:el.clientWidth,height:el.clientWidth}),shapes:fit&&!fit.reason?[{type:'line',x0:fit.minX,y0:fit.minY,x1:fit.maxX,y1:fit.maxY,line:{color:THEME.regression,width:2,dash:'dash'},layer:'below'}]:[],margin:{l:65,r:20,t:20,b:65},paper_bgcolor:THEME.card,plot_bgcolor:THEME.card,showlegend:false,font:{family:THEME.font,size:12,color:THEME.soft},xaxis:{title:{text:label(xf,xs)},zeroline:false,gridcolor:THEME.line},yaxis:distribution?{visible:false,range:[-.4,1]}:{title:{text:label(yf,ys)},zeroline:false,gridcolor:THEME.line},annotations:rs.length?[]:[{text:'No available values for this view',showarrow:false,x:.5,y:.5,xref:'paper',yref:'paper'}]},{responsive:distribution,displaylogo:false,modeBarButtonsToRemove:['select2d','lasso2d']});
 for(const event of ['plotly_hover','plotly_afterplot','plotly_relayout'])el.removeAllListeners(event);
 el.on('plotly_hover',e=>{if(e.points?.[0]?.curveNumber===0)spotlight(id,e.points[0].pointNumber);});
 el.on('plotly_afterplot',()=>overlays(id));el.on('plotly_relayout',()=>overlays(id));overlays(id);
 el.oncontextmenu=event=>{
  let i=event.target.closest?.('.protein-point')?.dataset.index;
  if(i===undefined){const l=el._fullLayout,b=el.querySelector('svg.main-svg').getBoundingClientRect(),x=(event.clientX-b.left)*l.width/b.width-l.xaxis._offset,y=(event.clientY-b.top)*l.height/b.height-l.yaxis._offset;let best=81;
   el._records.forEach((r,index)=>{const px=l.xaxis.d2p(el.data[0].x[index]),py=l.yaxis.d2p(el.data[0].y[index]);if(px<0||py<0||px>l.xaxis._length||py>l.yaxis._length)return;const distance=(px-x)**2+(py-y)**2;if(distance<best){best=distance;i=index;}});
  }
  if(i!==undefined){event.preventDefault();event.stopPropagation();toggle(el._records[Number(i)]);}
 };
}
async function render(){
 if(!D)return;const serial=++renderSerial;window.EXPLORER_READY=false;renderCohort();
 const f=$('feature').value;$('description').textContent=F[f].description;
 renderRanks();
 const pending=['domain','full'].map(s=>{const rs=D.records.filter(r=>valid(r.values[s][f])),summary=D.summaries[s][f];$('summary-'+s).textContent=`${rs.length}/${D.records.length} values · range ${fmt(summary.min)} to ${fmt(summary.max)} · median ${fmt(summary.median)}`;return plot('distribution-'+s,rs,[[f,s]],true);});
 const axes=[[$('x-feature').value,$('x-scale').value],[$('y-feature').value,$('y-scale').value]],rs=D.records.filter(r=>axes.every(([f,s])=>valid(r.values[s][f])));
 $('scatter-count').textContent=`${rs.length}/${D.records.length} proteins have values on both axes.`;pending.push(plot('scatter',rs,axes));
 await Promise.all(pending);if(serial===renderSerial)window.EXPLORER_READY=true;
}
function csv(records){if(!records.length)return '';const columns=[...new Set(records.flatMap(Object.keys))],quote=v=>'"'+String(v??'').replaceAll('"','""')+'"';return [columns.map(quote).join(','),...records.map(r=>columns.map(k=>quote(r[k])).join(','))].join('\r\n');}
function download(text,name,type='text/plain'){const url=URL.createObjectURL(new Blob([text],{type})),a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),2000);}
function familyMenu(){
 $('og-control').hidden=true;$('offline-og-control').hidden=false;$('open').hidden=true;
 const families=new Map(offlineDatasets.map(d=>[JSON.stringify([d.run,d.og]),d]));
 $('offline-og').innerHTML=[...families].map(([key,d])=>`<option value="${esc(key)}">${esc(d.og)} · ${esc(d.run.split('/').pop())}</option>`).join('');
 $('offline-og').value=JSON.stringify([D.run,D.og]);
}
async function currentCohort(all=false,collection=false){
 const items=all?[...cohort.values()]:exportRows(),scope=all||$('export-scope').value==='all';
 const avoid=[...avoidFlags.values()].filter(a=>scope||(a.run===D.run&&a.og===D.og));
 const datasets=new Map();
 const add=d=>{const key=ValidationCohort.key(d),prior=datasets.get(key);if(prior&&prior.provenance.fingerprint!==d.provenance.fingerprint)throw Error('Conflicting dataset versions; reopen a saved cohort.');datasets.set(key,d);};
 add(D);if(collection)offlineDatasets.forEach(add);items.forEach(item=>add(item.data));
 avoid.forEach(a=>{const d=loadedDatasets.get(ValidationCohort.key(a));if(!d)throw Error('Avoid flag has no comparison data.');add(d);});
 const core=items.map(({record:r,data:d})=>({run:d.run,og:d.og,domain:d.domain,protein_id:r.protein_id}));
 const controls=Object.fromEntries(['feature','rank-tail','x-feature','x-scale','y-feature','y-scale'].map(id=>[id,$(id).value]));
 return ValidationCohort.create([...datasets.values()],core,avoid,{run:D.run,og:D.og,domain:D.domain},controls);
}
async function exportCohort(kind){
 try{
  const saved=await currentCohort();
  if(kind==='json')download(JSON.stringify(saved,null,2)+'\n','validation_cohort.json','application/json');
  else if(kind==='csv')download(ValidationCohort.csv(ValidationCohort.rows(saved),COHORT_CONTRACT.csv_columns),'selected_properties.csv','text/csv');
  else download(ValidationCohort.fasta(saved,$('fasta-scale').value),'selected_'+($('fasta-scale').value==='domain'?'domains':'full_proteins')+'.fasta');
 }catch(error){status(error.message,true);}
}
async function restoreCohort(saved){
 await ValidationCohort.verify(saved); // Validate completely before replacing current selections.
 offlineDatasets=saved.datasets;config.offline=true;loadedDatasets.clear();cohort.clear();avoidFlags.clear();
 for(const d of offlineDatasets)loadedDatasets.set(ValidationCohort.key(d),d);
 const first=loadedDatasets.get(ValidationCohort.key(saved.active));
 for(const a of saved.avoid)avoidFlags.set(avoidKey(a,a),a);
 for(const item of ValidationCohort.items(saved))cohort.set(rowKey(item.record,item.data),item);
 $('run').value=first.run;$('og').value=first.og;
 $('domain').innerHTML=offlineDatasets.filter(d=>d.run===first.run&&d.og===first.og).map(d=>`<option value="${esc(d.domain)}">${esc(d.domain)} · ${d.records.length} proteins</option>`).join('');
 $('domain').value=first.domain;$('domain-control').hidden=false;
 await install(first);familyMenu();
 for(const id of ['feature','rank-tail','x-feature','x-scale','y-feature','y-scale'])if(saved.controls?.[id]&&[...$(id).options].some(o=>o.value===saved.controls[id]))$(id).value=saved.controls[id];
 $('snapshot').textContent='Save this explorer as HTML';setBusy(false);await render();
 status('Saved cohort opened offline · '+saved.core.length+' domain selections · '+saved.avoid.length+' avoid flags. Reload to return to live runs.');
}
async function snapshot(){
 const button=$('snapshot');button.disabled=true;
 try{
  const clone=document.documentElement.cloneNode(true);clone.querySelector('#snapshot').disabled=false;
  clone.querySelector('#initial-config').textContent='window.EXPLORER_CONFIG='+JSON.stringify({run:D.run,offline:true,style:config.style}).replaceAll('<','\\u003c')+';';
  const saved=await currentCohort(true,true);
  clone.querySelector('#initial-data').textContent=JSON.stringify(saved).replaceAll('<','\\u003c');
  for(const [id,path] of [['plotly-code','/plotly.js'],['cohort-code','/cohort.js'],['app-code','/app.js']]){const original=$(id),text=original.src?await (await fetch(path)).text():original.textContent,node=clone.querySelector('#'+id);node.removeAttribute('src');node.textContent=text.replace(/<\/script/gi,'<\\/script');}
  // Strip generated Plotly SVGs and cohort markup; initialization rebuilds the view.
  clone.querySelectorAll('.chart,.spotlight,#cohort,#avoid-members').forEach(el=>el.replaceChildren());
  download('<!doctype html>\n'+clone.outerHTML,offlineDatasets.length?'validation_og_explorer.html':`${D.og}_${D.domain}_explorer.html`,'text/html');
 }catch(error){status('Could not save HTML: '+error.message,true);}finally{button.disabled=false;}
}
// Equal total horizontal/vertical margins keep the data area square as well.
const scatterResize=new ResizeObserver(()=>{
 const el=$('scatter'),size=el.clientWidth;
 if(size>0&&el._fullLayout&&(el._fullLayout.width!==size||el._fullLayout.height!==size))
  Plotly.relayout(el,{width:size,height:size});
});
scatterResize.observe($('scatter'));
$('run').value=config.run||'';$('open-form').onsubmit=openOG;
$('offline-og').onchange=()=>{const [run,og]=JSON.parse($('offline-og').value);$('run').value=run;$('og').value=og;openOG();};
$('save-cohort').onclick=()=>exportCohort('json');
$('open-cohort').onclick=()=>$('cohort-file').click();
$('cohort-file').onchange=async()=>{const file=$('cohort-file').files[0];if(!file)return;setBusy(true);try{await restoreCohort(JSON.parse(await file.text()));}catch(error){status(error.message,true);}finally{$('cohort-file').value='';setBusy(false);}};
$('domain').onchange=async()=>{if(busy)return;setBusy(true);try{await loadDomain();}catch(error){status(error.message,true);}finally{setBusy(false);}};
for(const id of ['feature','rank-tail','x-feature','y-feature','x-scale','y-scale'])$(id).onchange=()=>render();
$('rank-movers').onclick=e=>{const button=e.target.closest('[data-rank-avoid]');if(button){const r=D.records.find(r=>r.protein_id===button.dataset.rankAvoid);if(r)toggleAvoid(r);}};
$('avoid-members').onclick=e=>{const button=e.target.closest('[data-clear-avoid]');if(button){avoidFlags.delete(button.dataset.clearAvoid);render();}};
$('export-avoid').onclick=async()=>{try{const saved=await currentCohort();download(ValidationCohort.csv(saved.avoid),'proteins_flagged_to_avoid.csv','text/csv');}catch(error){status(error.message,true);}};
$('protein').onchange=renderCohort;$('export-scope').onchange=renderCohort;
$('add').onclick=()=>{const r=D.records.find(r=>r.protein_id===$('protein').value);if(r&&!selected(r))toggle(r);};
$('clear-og').onclick=$('clear-plot').onclick=clearCurrent;
$('cohort').onclick=event=>{const button=event.target.closest('[data-remove]');if(button){cohort.delete(button.dataset.remove);render();}};
document.querySelectorAll('[data-export]').forEach(button=>button.onclick=()=>exportCohort(button.dataset.export));
$('audit').onclick=()=>download(csv(D.membership_audit),'membership_audit.csv','text/csv');$('snapshot').onclick=snapshot;
setBusy(false);
if(initial){
 (async()=>{
  if(initial.kind){await restoreCohort(initial);return;}
  const pool=offlineDatasets.length?offlineDatasets:[initial.data],first=initial.data||pool.find(d=>d.run===initial.active?.run&&d.og===initial.active?.og&&d.domain===initial.active?.domain)||pool[0];
  $('run').value=first.run;$('og').value=first.og;
  if(offlineDatasets.length){
   D=first;familyMenu();
   $('snapshot').textContent='Save this explorer as HTML';
  }
  $('domain').innerHTML=pool.filter(d=>d.og===first.og&&d.run===first.run).map(d=>`<option value="${esc(d.domain)}">${esc(d.domain)} · ${d.records.length} proteins</option>`).join('');$('domain').value=first.domain;$('domain-control').hidden=false;
  await install(first);
  for(const item of initial.avoid||[])if(pool.some(d=>d.run===item.run&&d.og===item.og))avoidFlags.set(avoidKey(item,item),item);
  for(const entry of initial.core||[]){const data=pool.find(d=>d.run===entry.run&&d.og===entry.og&&d.domain===entry.domain),r=data?.records.find(r=>r.protein_id===entry.protein_id);if(r&&!avoided(r,data))cohort.set(rowKey(r,data),{record:r,data});}
  for(const id of initial.selected||[]){const r=D.records.find(r=>r.protein_id===id);if(r&&!avoided(r))cohort.set(rowKey(r),{record:r,data:D});}
  for(const [id,value] of Object.entries(initial.controls||{}))if($(id))$(id).value=value;
  await render();status(offlineDatasets.length?`Offline explorer · ${new Set(pool.map(d=>d.og)).size} families · no server needed`:'Offline snapshot · '+D.og+' / '+D.domain);
 })().catch(error=>status(error.message,true));
}
