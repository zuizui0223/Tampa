#!/usr/bin/env node
// 317: source-pinned Zanzibar reanalysis. No raw data distributed.
const SOURCE={"repo":"project-seagrass/SeagrassFish","ref":"50e61a57384010997f6a282debe67ea651ec6568","files":{"plant":{"path":"Data/Seagrass_data.csv","blob":"965a6d2a098ca07ff47eac7ec3771aab38850c31"},"fish":{"path":"Data/enviro_seagrass_fish2.csv","blob":"98d90dd37762bd2388e396c98064ce763e0a8601"}}};
function analyze(plantText,fishText){
 const mean=x=>x.reduce((a,b)=>a+b,0)/x.length;
 const groups=(a,f)=>{let m=new Map();for(const x of a){const k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 const assert=(p,s)=>{if(!p)throw Error(s)};
 const parse=(s,d)=>{const z=s.trim().split(/\r?\n/).map(x=>x.split(d));const h=z.shift();assert(z.every(r=>r.length===h.length),"width");return z.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))};
 const num=x=>typeof x==="string"&&x.trim()!==""&&Number.isFinite(+x)?+x:null;
 const p=parse(plantText,";"),f=parse(fishText,"\t");
 assert(p.length===1210&&f.length===55,"source row drift");
 const plots=[...groups(p,r=>+r.sample)].sort((a,b)=>a[0]-b[0]).map(([id,z])=>{
  assert(z.length===22&&new Set(z.map(r=>r.site)).size===1,"plot grouping");
  const vars=["%_seagrass","species","canopy","shoot_density"];assert(z.every(r=>vars.every(k=>num(r[k])!==null)),"missing plant value");
  assert(z.every(r=>+r["%_seagrass"]>=0&&+r["%_seagrass"]<=100&&+r.canopy>=0&&+r.shoot_density>=0&&+r.species>=0),"invalid plant");
  const pos=z.filter(r=>+r["%_seagrass"]>0);
  return {id,site:z[0].site,occ:pos.length/22,cover:mean(z.map(r=>+r["%_seagrass"])),plantRich:mean(z.map(r=>+r.species)),height:pos.length?mean(pos.map(r=>+r.canopy)):null,shoot:pos.length?mean(pos.map(r=>+r.shoot_density)):null}
 });
 const fish=f.map((r,i)=>({i:i+1,site:r.Site,sub:r["Sub sample"],cover:num(r.SCov),plantRich:num(r.Sric),maxn:num(r.MaxN),rich:num(r["Fish.Ric"]),depth:num(r.Depth),human:num(r["Human.development"]),fishPressure:r["Fishing.pressure"],mangrove:num(r["D.mangrove"]),reef:num(r["D.coral"]),landing:num(r["D.landing site"]),catchment:num(r["D.catchment"])}));
 assert(new Set(fish.map(r=>r.site+"|"+r.sub)).size===55,"fish duplicate plot key");
 const equiv=(p,r)=>p.site===r.site&&Math.abs(p.cover-r.cover)<1e-5&&Math.abs(p.plantRich-r.plantRich)<1e-5;
 const candidates=fish.map(r=>plots.filter(p=>equiv(p,r)));
 const used=new Map();for(const z of candidates)for(const p of z)used.set(p.id,(used.get(p.id)||0)+1);
 const row=(p,r)=>({...r,...p,sourceRow:r.i});
 const strict=fish.flatMap((r,i)=>candidates[i].length===1&&used.get(candidates[i][0].id)===1?[row(candidates[i][0],r)]:[]);
 const order=fish.flatMap((r,i)=>equiv(plots[i],r)?[row(plots[i],r)]:[]);
 const audit={plantRows:p.length,fishRows:f.length,plots:plots.length,sites:new Set(plots.map(r=>r.site)).size,uniqueMatches:strict.length,ambiguousFish:candidates.filter(z=>z.length>1).length,unmatchedFish:candidates.filter(z=>z.length===0).length,orderSupported:order.length,orderSiteCoverAgreement:fish.filter((r,i)=>r.site===plots[i].site&&Math.abs(r.cover-plots[i].cover)<1e-5).length,fullOccupancyRaw:plots.filter(r=>r.occ===1).length,strictFullOccupancy:strict.filter(r=>r.occ===1).length,unmatchedLedger:fish.flatMap((r,i)=>!candidates[i].length?[{row:r.i,site:r.site,sourcePlantMeanRichness:r.plantRich,orderedPlantMeanRichness:plots[i].plantRich}]:[])};
 const valid=r=>r.occ>0&&[r.cover,r.height,r.shoot,r.plantRich,r.maxn,r.rich,r.depth,r.human,r.mangrove,r.reef,r.landing,r.catchment].every(x=>x!==null&&Number.isFinite(x)&&x>=0)&&r.maxn%1===0&&r.rich%1===0&&["low","high"].includes(r.fishPressure);
 const features={depth:r=>Math.log1p(r.depth),occ:r=>r.occ,cover:r=>r.cover,height:r=>Math.log1p(r.height),shoot:r=>Math.log1p(r.shoot),plantRich:r=>r.plantRich,human:r=>Math.log1p(r.human),fishing:r=>+(r.fishPressure==="high"),mangrove:r=>Math.log1p(r.mangrove),reef:r=>Math.log1p(r.reef),landing:r=>Math.log1p(r.landing),catchment:r=>Math.log1p(r.catchment),maxn:r=>Math.log1p(r.maxn)};
 const weights=a=>{const g=groups(a,r=>r.site);return a.map(r=>1/g.size/g.get(r.site).length)};
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 function solve(A,y){let a=A.map((r,i)=>[...r,y[i]]),n=y.length;for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(a[k][i])>Math.abs(a[j][i]))j=k;if(Math.abs(a[j][i])<1e-10)return null;[a[j],a[i]]=[a[i],a[j]];let d=a[i][i];for(let k=i;k<=n;k++)a[i][k]/=d;for(let l=0;l<n;l++)if(l!==i){const z=a[l][i];for(let k=i;k<=n;k++)a[l][k]-=z*a[i][k]}}return a.map(r=>r[n])}
 function fit(X,y,w,ridge=0,intercept=false){const n=X[0].length,A=Array.from({length:n},()=>Array(n).fill(0)),b=Array(n).fill(0);for(let i=0;i<X.length;i++)for(let j=0;j<n;j++){b[j]+=w[i]*X[i][j]*y[i];for(let k=0;k<n;k++)A[j][k]+=w[i]*X[i][j]*X[i][k]}for(let j=0;j<n;j++)if(!intercept||j!==0)A[j][j]+=ridge;return solve(A,b)}
 const support=a=>({plots:a.length,sites:new Set(a.map(r=>r.site)).size,full:a.filter(r=>r.occ===1).length,fishZero:a.filter(r=>r.maxn===0).length,siteCounts:Object.fromEntries([...groups(a,r=>r.site)].map(([k,v])=>[k,v.length]))});
 const endpoint=(r,e)=>Math.log1p(r[e]);
 function within(a,e,cond=false){
  const g=groups(a,r=>r.site);a=a.filter(r=>g.get(r.site).length>=3);const s=support(a);if(a.length<15||s.sites<3)return {...s,status:"STOP_support"};
  const fs=["depth","occ","cover","height","shoot",...(cond?["maxn"]:[])];const X=a.map(r=>fs.map(k=>features[k](r))),y=a.map(r=>endpoint(r,e)),w=weights(a),gg=groups(a.map((r,i)=>({site:r.site,i})),r=>r.site);
  for(const z of gg.values()){const ix=z.map(r=>r.i),u=mean(ix.map(i=>y[i])),v=fs.map((_,j)=>mean(ix.map(i=>X[i][j])));for(const i of ix){y[i]-=u;X[i]=X[i].map((x,j)=>x-v[j])}}
  const sd=fs.map((_,j)=>Math.sqrt(dot(w,X.map(r=>r[j]**2)))),ix=fs.map((_,i)=>i).filter(i=>sd[i]>1e-9);
  if(!["cover","height","shoot"].every(k=>ix.includes(fs.indexOf(k))))return {...s,status:"STOP_variation"};
  if(a.length-s.sites-ix.length<8)return {...s,status:"STOP_df"};
  const A=X.map(r=>ix.map(j=>r[j]/sd[j])),b=fit(A,y,w);if(!b)return {...s,status:"STOP_rank"};
  return {...s,status:"estimated",adequate:s.sites>=6&&s.plots>=25,coefficients:Object.fromEntries(ix.map((j,k)=>[fs[j],b[k]])),sd:Object.fromEntries(fs.map((k,j)=>[k,sd[j]]))};
 }
 function held(a,context=false){
  const fs=["depth","occ","human","fishing",...(context?["mangrove","reef","landing","catchment"]:[])],specs=[fs,[...fs,"cover"],[...fs,"cover","height","shoot"],[...fs,"cover","height","shoot","plantRich"]];
  const folds=[];
  for(const [s,te] of groups(a,r=>r.site)){const tr=a.filter(r=>r.site!==s);if(tr.length<20||new Set(tr.map(r=>r.site)).size<5)continue;
   const w=weights(tr),mse=[];
   for(const f of specs){const mu=f.map(k=>dot(w,tr.map(r=>features[k](r)))),sd=f.map((k,j)=>Math.sqrt(dot(w,tr.map(r=>(features[k](r)-mu[j])**2)))),transform=r=>[1,...f.map((k,j)=>(features[k](r)-mu[j])/(sd[j]>1e-9?sd[j]:1))];const X=tr.map(transform),V=te.map(transform);
    mse.push(["maxn","rich"].map(e=>{const beta=fit(X,tr.map(r=>endpoint(r,e)),w.map(x=>x*tr.length),1,true);assert(beta!==null,"ridge singular");return mean(te.map((r,i)=>(endpoint(r,e)-Math.max(0,dot(V[i],beta)))**2))}));
   }folds.push({site:s,n:te.length,mse})
  }
  if(!folds.length)return {status:"STOP_folds"};
  const m=specs.map((_,i)=>[0,1].map(j=>mean(folds.map(z=>z.mse[i][j]))));
  const skill=m.map((v,i)=>({model:["environment","plus_cover","plus_structure","plus_plant_richness"][i],mse:v,skillVsBase:v.map((x,j)=>1-x/m[0][j]),skillVsPrevious:i?v.map((x,j)=>1-x/m[i-1][j]):null,siteWinsVsBase:v.map((_,j)=>folds.filter(z=>z.mse[i][j]<z.mse[0][j]).length)}));
  return {status:"estimated",sites:folds.length,plots:folds.reduce((s,r)=>s+r.n,0),endpoints:["log1p_MaxN","log1p_Fish_Ric"],models:skill,folds}
 }
 const panel=a=>{a=a.filter(valid);const primary={maxn:within(a,"maxn"),rich:within(a,"rich"),rich_conditional_MaxN:within(a,"rich",true)};const loo={};for(const s of new Set(a.map(r=>r.site))){const z=a.filter(r=>r.site!==s);loo[s]={maxn:within(z,"maxn"),rich:within(z,"rich"),rich_conditional_MaxN:within(z,"rich",true)}}return {support:support(a),within:primary,leaveSiteOut:loo,heldSite:held(a),heldSiteContext:held(a,true)}};
 return {audit,panels:{strict_full:panel(strict.filter(r=>r.occ===1)),strict_90:panel(strict.filter(r=>r.occ>=.9)),strict_any:panel(strict),order_full:panel(order.filter(r=>r.occ===1)),order_any:panel(order)},limits:["Cross-sectional observational source, one island. Original paper already found structure and cover associations. Strict join by independently matching published vegetation summaries, not raw fish plot identifier. Order sensitivity uses documented source script order with agreement checks; exclude unmatched row.","MaxN is published relative count index; conditional richness is not count rarefaction. Equal-site held-site evaluation is internal geographic transfer, not another country or causal evidence. Full observed occupancy means 22/22 sampled quadrats, not total meadow extent."]}
}
async function main(){const fs=require('node:fs'),crypto=require('node:crypto');const load=async k=>{const s=SOURCE.files[k],url='https://raw.githubusercontent.com/'+SOURCE.repo+'/'+SOURCE.ref+'/'+s.path;const r=await fetch(url);if(!r.ok)throw Error(url+' '+r.status);const b=Buffer.from(await r.arrayBuffer());const sha=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(sha!==s.blob)throw Error('source blob mismatch '+sha);return b.toString('utf8')};const d=analyze(await load('plant'),await load('fish'));fs.mkdirSync('zanzibar_occupancy_fish',{recursive:true});fs.writeFileSync('zanzibar_occupancy_fish/results.json',JSON.stringify({source:SOURCE,result:d},null,2)+'\n');console.log('ZANZIBAR_JSON '+JSON.stringify(d));}
if(require.main===module)main().catch(e=>{console.error(e);process.exitCode=1});
