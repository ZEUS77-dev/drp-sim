const E=require('./engine.js').MidrexSim;
const RG={oxide:[180,320],feoOx:[0,2],gangue:[1.5,6],loi:[0,4],oxLoss:[0.5,3],tzNG:[0,6563],czNG:[0,400],upperSeal:[1000,3590],procGas:[130000,193032],recycle:[0,60000],Tps:[50,70],Ptop:[0.2,0.6],feedNG:[25000,42000],Tref:[880,990],enrichNG:[0,10591],o2:[0,4000],flueO2:[0.5,4],auxNG:[0,3564],auxAir:[0,50000],Tamb:[10,48],hrSP:[1000,1175],ejAir:[250000,538692],Tsw:[20,38],swPW:[5000,12000],swMCW:[500,1002],hdri:[0,200],reox:[0,3]};
let bad=0,maxit=0,tmax=0;
for(let k=0;k<400;k++){const inp={};for(const p in RG){const[a,b]=RG[p];inp[p]=a+Math.random()*(b-a);}
 const t=Date.now();let r;try{r=E.simulate(inp);}catch(e){bad++;console.log('THROW',e.message);continue;}
 const dt=Date.now()-t;tmax=Math.max(tmax,dt);maxit=Math.max(maxit,r.K.iter);
 const vals=[r.K.product,r.K.Mprod,r.K.Tb,r.K.Ttop,r.K.ngGcalt,r.K.TflueOut,r.K.Tstack,r.K.Pd,r.K.Tpc];
 if(vals.some(v=>!isFinite(v))||r.K.iter>=79){bad++; if(bad<6)console.log('BAD',r.K.iter,JSON.stringify(inp,(k,v)=>typeof v=='number'?+v.toFixed(0):v),vals.map(v=>+(+v).toFixed(1)));}}
console.log('bad',bad,'maxit',maxit,'tmax ms',tmax);
