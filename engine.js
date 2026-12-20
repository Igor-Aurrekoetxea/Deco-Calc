/* Modelo docente independiente: ecuaciones y coeficientes públicos de Bühlmann.
   Tablas B/C: https://wrobell.dcmod.org/decotengu/_modules/decotengu/model.html
   Convenciones de planificación discretizadas propias. No usar para buceo real. */
(function(root){
'use strict';
const WVP=.0627, LN2=Math.LN2, AIRN=.7902;
const common={nT:[5,8,12.5,18.5,27,38.3,54.3,77,109,146,187,239,305,390,498,635],
 hT:[1.88,3.02,4.72,6.99,10.21,14.48,20.53,29.11,41.20,55.19,70.69,90.34,115.29,147.42,188.24,240.03],
 nB:[.5578,.6514,.7222,.7825,.8126,.8434,.8693,.8910,.9092,.9222,.9319,.9403,.9477,.9544,.9602,.9653],
 hA:[1.6189,1.3830,1.1919,1.0458,.9220,.8205,.7305,.6502,.5950,.5545,.5333,.5189,.5181,.5176,.5172,.5119],
 hB:[.4770,.5747,.6527,.7223,.7582,.7957,.8279,.8553,.8757,.8903,.8997,.9073,.9122,.9171,.9217,.9267]};
const models={
 B:{...common,name:'ZHL-16B + GF',nA:[1.1696,1,.8618,.7562,.6667,.56,.4947,.45,.4187,.3798,.3497,.3223,.285,.2737,.2523,.2327]},
 C:{...common,name:'ZHL-16C + GF',nT:[4,...common.nT.slice(1)],hT:[1.51,...common.hT.slice(1)],nA:[1.2599,1,.8618,.7562,.62,.5043,.441,.4,.375,.35,.3295,.3065,.2835,.261,.248,.2327],nB:[.5050,...common.nB.slice(1)],hA:[1.7424,...common.hA.slice(1)],hB:[.4245,...common.hB.slice(1)]}
};
const defaults={depth:50,time:25,timeMode:'runtime',down:14,up:9,slow:5,last:3,step:3,surface:1,gradient:.1,water:'salt',gfl:50,gfh:75,ppBottom:1.4,ppDeco:1.6,switchMin:2,sac:18,sacDeco:18,vpm:2,gfs:85,gases:[{name:'Trimix 21/35',o:21,h:35,enabled:true},{name:'EAN50',o:50,h:0,enabled:true},{name:'O₂',o:100,h:0,enabled:true}]};
function config(raw){const c={...defaults,...raw}; const pos=(k,min,max)=>{if(!Number.isFinite(c[k])||c[k]<min||c[k]>max)throw Error('Valor no válido: '+k);}; pos('depth',3,100);pos('time',0,240);pos('down',1,30);pos('up',1,30);pos('slow',1,20);pos('surface',.7,1.2);pos('gradient',.09,.11);pos('gfl',1,100);pos('gfh',1,100);pos('ppBottom',.5,1.6);pos('ppDeco',.5,1.6);pos('switchMin',0,10);pos('sac',1,80);pos('sacDeco',1,80);if(c.gfl>c.gfh)throw Error('GF bajo debe ser menor o igual que GF alto.');if(![3,6].includes(c.last)||c.step!==3)throw Error('Paradas de 3 m; última parada de 3 o 6 m.');if(c.timeMode==='runtime'&&c.time+1e-8<c.depth/c.down)throw Error('El tiempo total es menor que el descenso.');if(!Array.isArray(c.gases)||!c.gases.length||c.gases.length>8)throw Error('Introduce de 1 a 8 mezclas.');c.gases=c.gases.map((g,i)=>{const o=Number(g.o),h=Number(g.h);if(!Number.isFinite(o)||!Number.isFinite(h)||o<1||h<0||o+h>100)throw Error('Composición no válida en gas '+(i+1));const maxDepth=i===0||g.maxDepth==null||g.maxDepth===''?null:Number(g.maxDepth);if(maxDepth!==null&&(!Number.isFinite(maxDepth)||maxDepth<c.last||maxDepth>99||maxDepth%3!==0))throw Error('Profundidad manual del gas '+(i+1)+': usa un múltiplo de 3 m, desde la última parada hasta 99 m.');if(i>0&&g.enabled!==false&&maxDepth!==null&&o/100*(c.surface+c.gradient*maxDepth)>c.ppDeco+1e-8)throw Error('Profundidad manual del gas '+(i+1)+' supera el límite de ppO₂ deco elegido.');return {...g,id:i,o:o/100,h:h/100,n:(100-o-h)/100,maxDepth,enabled:i===0||g.enabled!==false};}); if(c.surface*c.gases[0].o<.16)throw Error('Gas de fondo fuera del dominio de esta versión OC (hipóxico en superficie).');if((c.surface+c.depth*c.gradient)*c.gases[0].o>c.ppBottom+1e-8)throw Error('La ppO₂ de fondo calculada supera el límite de fondo elegido ('+c.ppBottom+' bar).');return c;}
const pressure=(c,d)=>c.surface+d*c.gradient;
function initial(c){return Array.from({length:16},()=>[AIRN*(c.surface-WVP),0]);}
function schreiner(p,pi,r,t,half){if(t<=0)return p;const k=LN2/half;return pi+r*(t-1/k)-(pi-p-r/k)*Math.exp(-k*t);}
function load(tissues,m,c,d1,d2,t,g){if(t<=0)return tissues.map(a=>a.slice());const p=pressure(c,d1)-WVP,r=(d2-d1)*c.gradient/t;return tissues.map(([n,h],i)=>[Math.max(0,schreiner(n,p*g.n,r*g.n,t,m.nT[i])),Math.max(0,schreiner(h,p*g.h,r*g.h,t,m.hT[i]))]);}
function ab(m,i,n,h){const p=n+h;return p>1e-12?[(m.nA[i]*n+m.hA[i]*h)/p,(m.nB[i]*n+m.hB[i]*h)/p]:[m.nA[i],m.nB[i]];}
function ceiling(tissues,m,gf){let p=-Infinity,lead=0;for(let i=0;i<16;i++){const [n,h]=tissues[i], [a,b]=ab(m,i,n,h);const q=(n+h-gf*a)/(1-gf+gf/b);if(q>p){p=q;lead=i;}}return {p,lead};}
function surfaceGF(tissues,m,p){let max=-Infinity,lead=0;for(let i=0;i<16;i++){const [n,h]=tissues[i],[a,b]=ab(m,i,n,h);const x=(n+h-p)/(a+p/b-p);if(x>max){max=x;lead=i;}}return {value:100*max,lead};}
function gfAt(c,d,anchor){return (anchor>0?c.gfh+(c.gfl-c.gfh)*Math.max(0,Math.min(1,d/anchor)):c.gfh)/100;}
function gasAt(c,d){const p=pressure(c,d);let best=c.gases[0];for(const g of c.gases.slice(1)){if(g.enabled&&g.o>best.o+1e-9&&g.o*p<=c.ppDeco+1e-9&&(g.maxDepth===null||d<=g.maxDepth+1e-9))best=g;}return best;}
function targetGrid(c,d){const all=[];let z=Math.ceil(d/3-1e-9)*3-3;for(;z>=c.last;z-=3)all.push(z);all.push(0);return all;}
const limits=[[.6,720],[.7,570],[.8,450],[.9,360],[1,300],[1.1,240],[1.2,210],[1.25,195],[1.3,180],[1.35,165],[1.4,150],[1.45,135],[1.5,120],[1.55,83],[1.6,45]];
function cnsRate(pp){if(pp<.6)return 0;if(pp>1.6+1e-8)return NaN;for(let i=1;i<limits.length;i++){if(pp<=limits[i][0]+1e-9){let a=limits[i-1],b=limits[i];let limit=a[1]+(b[1]-a[1])*(pp-a[0])/(b[0]-a[0]);return 100/limit;}}return 100/45;}
function traceSegment(tissue,m,c,d1,d2,t,g,f,check){const steps=Math.max(1,Math.ceil(t/.1));let s=tissue,ok=true,margin=Infinity;const trace=[];for(let j=1;j<=steps;j++){const dep=d1+(d2-d1)*j/steps,prev=d1+(d2-d1)*(j-1)/steps,dt=t/steps;s=load(s,m,c,prev,dep,dt,g);const lim=ceiling(s,m,f(dep));const delta=pressure(c,dep)-lim.p;margin=Math.min(margin,delta);if(check&&delta<-1e-7)ok=false;trace.push({d:dep,dt,tissues:s,ceiling:Math.max(0,(lim.p-c.surface)/c.gradient),lead:lim.lead,gf:surfaceGF(s,m,pressure(c,dep)).value,pp:pressure(c,(dep+prev)/2)*g.o});if(!ok)break;}return {s,ok,trace,margin};}
function direct(c,m,tissue,d){return traceSegment(tissue,m,c,d,0,d/c.up,c.gases[0],()=>c.gfh/100,true).ok;}
function ndl(c,m,d){const g=c.gases[0];if(pressure(c,d)*g.o>c.ppBottom+1e-8)return null;const desc=load(initial(c),m,c,0,d,d/c.down,g);const start=dt=>load(desc,m,c,d,d,dt,g);if(!direct(c,m,start(0),d))return {bottom:0,capped:false,descentFails:true};let lo=0,hi=240;if(direct(c,m,start(hi),d))return {bottom:hi,capped:true,descentFails:false};for(let k=0;k<19;k++){const mid=(lo+hi)/2;if(direct(c,m,start(mid),d))lo=mid;else hi=mid;}return {bottom:lo,capped:false,descentFails:false};}
function simulate(raw,key){const c=config(raw),m=models[key];if(!m)throw Error('Modelo no implementado.');const bottom=c.gases[0],downTime=c.depth/c.down,hold=c.timeMode==='runtime'?c.time-downTime:c.time;
 let s=initial(c),t=0,d=0,anchor=null,gas=bottom,stops=[],changes=[],rows=[],points=[],volumes=c.gases.map(()=>0),cns=0,otu=0,minMargin=Infinity,halt=null;
 function point(dep,gas,ph){const lim=ceiling(s,m,anchor===null?c.gfl/100:gfAt(c,dep,anchor));points.push({t,d:dep,g:gas.id,phase:ph,n:s.map(x=>x[0]),h:s.map(x=>x[1]),ceiling:Math.max(0,(lim.p-c.surface)/c.gradient),lead:lim.lead,gf:surfaceGF(s,m,pressure(c,dep)).value,pp:pressure(c,dep)*gas.o});}
 point(0,gas,'Inicio');
 function commit(dep,dur,g,phase,part){if(dur<1e-9)return;const from=d,start=t,trace=part||traceSegment(s,m,c,d,dep,dur,g,x=>anchor===null?c.gfl/100:gfAt(c,x,anchor),false);if(!trace.ok)throw Error('Tramo rechazado');let lastD=d;for(const p of trace.trace){t+=p.dt;s=p.tissues;d=p.d;const avgP=pressure(c,(lastD+d)/2);volumes[g.id]+=p.dt*avgP/c.surface*(phase==='Descenso'||phase==='Fondo'?c.sac:c.sacDeco);const ppAta=p.pp/1.01325;cns+=p.dt*cnsRate(ppAta);if(ppAta>.5)otu+=p.dt*Math.pow((ppAta-.5)/.5,5/6);points.push({t,d,g:g.id,phase,n:s.map(x=>x[0]),h:s.map(x=>x[1]),ceiling:p.ceiling,lead:p.lead,gf:p.gf,pp:pressure(c,d)*g.o});lastD=d;}
 t=start+dur;d=dep;minMargin=Math.min(minMargin,trace.margin);rows.push({phase,from,to:dep,duration:dur,end:t,gas:g.id});}
 commit(c.depth,downTime,bottom,'Descenso');commit(c.depth,hold,bottom,'Fondo');const bottomEnd=t,bottomState=s.map(x=>x.slice());
 // Sin paradas: una sola subida, gas de fondo y GF alto fijo.
 if(direct(c,m,s,d)){anchor=0;const tr=traceSegment(s,m,c,d,0,d/c.up,bottom,()=>c.gfh/100,true);commit(0,d/c.up,bottom,'Ascenso libre',tr);}
 else{
  // Búsqueda secuencial de la primera parada con GF bajo; chequeo a intervalos ≤ 0,1 min.
  const grid=targetGrid(c,d);for(const target of grid){
   let g=gasAt(c,d);if(d===c.depth)g=bottom;
   const switching=g.id!==gas.id, minimum=switching?c.switchMin:0;
   const start=t,depth=d;
   if(switching){changes.push({depth,time:t,from:gas.id,to:g.id,minimum});gas=g;}
   let duration=(d-target)/(anchor===null&&!stops.length&&minimum===0?c.up:c.slow);
   let f=anchor===null?()=>c.gfl/100:x=>gfAt(c,x,anchor);
   let trial=traceSegment(s,m,c,d,target,duration,g,f,true),forceFirst=false;
   const establishAnchor=()=>{
     if(Math.abs(d/3-Math.round(d/3))>1e-8||d<c.last)throw Error('La primera etapa no alcanza una parada de la rejilla; fuera del dominio del simulador.');
     anchor=d;halt=d;forceFirst=t-start<1e-8;f=x=>gfAt(c,x,anchor);
     duration=(d-target)/c.slow;trial=traceSegment(s,m,c,d,target,duration,g,f,true);
   };
   if(!trial.ok&&anchor===null)establishAnchor();
   let count=0;
   while(forceFirst||!trial.ok||t-start<minimum-1e-8){
     forceFirst=false;
     if(++count>360||t>720)throw Error('No converge en el dominio temporal del simulador.');
     const left=minimum-(t-start);
     commit(d,left>1e-8?Math.min(1,left):1,g,'Parada');
     trial=traceSegment(s,m,c,d,target,duration,g,f,true);
     if(!trial.ok&&anchor===null)establishAnchor();
   }
   if(t-start>1e-8)stops.push({depth,time:Math.round((t-start)*1e9)/1e9,start,end:t,gas:g.id,switching});
   commit(target,duration,g,'Ascenso',trial);
  }
  if(d!==0)throw Error('Perfil incompleto.');
 }
 const finalGF=surfaceGF(s,m,c.surface),n=ndl(c,m,c.depth),stopTime=stops.reduce((a,b)=>a+b.time,0);
 // Compactación de filas de exposición estacionaria.
 const merged=[];for(const r of rows){const a=merged.at(-1);if(a&&a.phase===r.phase&&r.phase==='Parada'&&a.to===r.to&&a.gas===r.gas){a.duration+=r.duration;a.end=r.end;}else merged.push({...r});}
 return {key,model:m.name,c,points,rows:merged,stops,changes,volumes,cns,otu,bottomEnd,bottomState,first:stops.length?stops[0].depth:null,anchor:halt,stopTime,total:t,tts:t-bottomEnd,ndl:n,remaining:n?Math.max(0,n.bottom-hold):null,surfaceGF:finalGF.value,lead:finalGF.lead,minMargin,gasNames:c.gases.map(x=>x.name)};
}
function summaryRows(rows){
 const out=[];
 for(const raw of rows){
   const r={...raw},a=out.at(-1),moving=r.phase==='Ascenso'||r.phase==='Ascenso libre';
   if(a&&moving&&a.phase===r.phase&&a.gas===r.gas&&Math.abs(a.to-r.from)<1e-8){
      a.to=r.to;a.duration+=r.duration;a.end=r.end;
   }else out.push(r);
 }
 return out;
}
function ndlCurve(raw,key){const c=config(raw),m=models[key];const depths=[...new Set([6,9,12,15,18,21,24,27,30,33,36,39,42,45,48,50,54,60,66,72,78,84,90,96,100,c.depth])].filter(d=>d<=Math.max(60,c.depth)).sort((a,b)=>a-b);return depths.map(d=>({d,...(ndl(c,m,d)||{bottom:null})}));}
function validate(){const result=[];const check=(name,got,expected,tol)=>result.push({name,got,expected,tol,pass:Number.isFinite(got)&&Math.abs(got-expected)<=tol});
 let a=.7902*(1-WVP);a=schreiner(a,.68*(1-WVP),1.36,1.5,5);check('Schreiner · descenso EAN32',a,.919397,1e-6);a=schreiner(a,.68*(4-WVP),0,20,5);check('Schreiner · fondo EAN32',a,2.567491,1e-6);a=schreiner(a,.68*(4-WVP),-.68,2,5);check('Schreiner · ascenso EAN32',a,2.42184,1e-6);check('Bühlmann GF · techo compartimento 1',(a-.3*1.1696)/(1-.3+.3/.5578),1.6730607,2e-6);
 check('Haldane · una semivida',schreiner(0,2,0,5,5),1,1e-12);check('Equilibrio · presión constante',schreiner(2,2,0,100,5),2,1e-12);
 for(const k of ['B','C']){const r=simulate(defaults,k);check(k+' · llegada a superficie',r.points.at(-1).d,0,1e-8);check(k+' · balance temporal',r.rows.reduce((a,b)=>a+b.duration,0),r.total,1e-7);check(k+' · balance de paradas',r.rows.filter(x=>x.phase==='Parada').reduce((a,b)=>a+b.duration,0),r.stopTime,1e-8);check(k+' · techo de superficie',Math.max(0,r.surfaceGF-defaults.gfh),0,1e-5);check(k+' · presiones tisulares no negativas',Math.min(0,...r.points.flatMap(x=>[...x.n,...x.h])),0,1e-12);}
 const ref=simulate({...defaults,depth:40,time:35,timeMode:'bottom',down:20,up:10,slow:10,surface:1.01325,gradient:.09985,gfl:30,gfh:85,gases:[{name:'Aire',o:21,h:0,enabled:true}]},'B');
 check('Perfil publicado DecoTengu B · tiempo de paradas',ref.stopTime,55,1e-8);
 const expected=[[21,1],[18,1],[15,2],[12,5],[9,7],[6,14],[3,25]];
 check('Perfil publicado DecoTengu B · concordancia de paradas',ref.stops.length===expected.length&&ref.stops.every((x,i)=>x.depth===expected[i][0]&&x.time===expected[i][1])?1:0,1,1e-8);
 // New feature checks do not replace the original mathematical examples.
 const manual={...defaults,gases:defaults.gases.map((g,i)=>i===1?{...g,maxDepth:15}:g)};
 for(const k of ['B','C']){
   const r=simulate(manual,k),q=r.changes.find(x=>x.to===1);
   check(k+' · cambio manual en rejilla',q?.depth??-1,15,1e-8);
   check(k+' · mínimo de cambio',q&&r.changes.every(ch=>r.stops.some(z=>z.depth===ch.depth&&z.gas===ch.to&&z.time+1e-8>=ch.minimum))?1:0,1,1e-8);
   check(k+' · límites de gases deco',r.points.every(x=>x.g===0||x.pp<=r.c.ppDeco+1e-8)?1:0,1,1e-8);
   check(k+' · resumen conserva tiempo',summaryRows(r.rows).reduce((a,b)=>a+b.duration,0),r.total,1e-7);
   check(k+' · resumen conserva paradas',summaryRows(r.rows).filter(x=>x.phase==='Parada').length,r.rows.filter(x=>x.phase==='Parada').length,1e-8);
 }
 const frac=simulate({...manual,switchMin:.5},'B');
 check('Cambio fraccional · mínimos registrados',frac.changes.every(ch=>frac.stops.some(z=>z.depth===ch.depth&&z.gas===ch.to&&z.time+1e-8>=.5))?1:0,1,1e-8);
 const noStop=simulate({...defaults,depth:12,time:5,gases:[{name:'Aire',o:21,h:0},{name:'Deco',o:50,h:0}]},'B');
 check('NDL · no cambia gas en ascenso directo',noStop.changes.length,0,1e-8);
 const rejects=c=>{try{config(c);return 0;}catch(e){return 1;}};
 check('Validación · límite fondo',rejects({...defaults,ppBottom:1}),1,1e-8);
 check('Validación · profundidad manual supera límite',rejects({...manual,gases:manual.gases.map((g,i)=>i===1?{...g,maxDepth:30}:g)}),1,1e-8);
 check('Validación · límite temporal cambio',rejects({...defaults,switchMin:-1}),1,1e-8);
 return result;
}
const api={models,defaults,config,schreiner,load,ceiling,initial,pressure,surfaceGF,simulate,summaryRows,ndlCurve,validate};
if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.DecoEngine=api;
})(typeof globalThis!=='undefined'?globalThis:this);
