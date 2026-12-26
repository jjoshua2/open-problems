function alternate(base,therm,refined){
const Q=10n**12n,eq=(a,b)=>a[0]*b[1]===b[0]*a[1],lt=(a,b)=>a[0]*b[1]<b[0]*a[1],up=a=>(Q*a[0]+a[1]-1n)/a[1],read=a=>a.map(BigInt),one=[1n,1n];let ground=[],thermal=[],nstrict=0,tstrict=0;
for(let C of base){let N=BigInt(C.N),U=C.N===504?-6093634181260n:-6091303150188n,Lg=C.open?-6203125000000n:-6210000000000n,ku=(C.open?1252n:C.N===504?1274n:1276n)*10n**9n;
let S0=[459n,146n,52n].map((c,i)=>(1387n+c)*10n**9n+BigInt(i+1)*(Lg+5900000000000n+ku)/5n),s=S0.reduce((a,b)=>a<b?a:b),xi=S0.indexOf(s)+1;
for(let row of C.rows){let k=BigInt(row.k),elig=3n*(k+1n)<N&&2n*k<N;
if(elig!==row.eligible)throw Error("guard");if(!elig){if(BigInt(row.capUp)!==Q)throw Error("inel");continue}
let chargePenalty=0n;if(k){let a=[];for(let h=0n;h<=k;h++)a.push(54n*(h%2n)-40n*h-40n);chargePenalty=-a.reduce((x,y)=>x<y?x:y)/10n;}
let B=k?BigInt(refined?8:16)*(k+2n):4n,LP=-5900000000000n*N-Q*chargePenalty,G=LP-N*U;
if(LP!==BigInt(row.Lscaled)*10n**6n||G!==BigInt(row.gap12)||B!==BigInt(row.B)||chargePenalty!==BigInt(row.penalty))throw Error("ground data");
let cap=G>0n?[B*Q*Q,B*Q*Q+G*G]:one;if(!eq(cap,read(row.cap))||up(cap)!==BigInt(row.capUp))throw Error("ground cap");nstrict+=lt(cap,one)?1:0;ground.push({N:C.N,open:C.open,k:row.k,capUp:String(up(cap))});
for(let t of [5n,10n,20n,30n,40n,50n,60n,80n,100n]){let best=one,w=null;
if(G>0n)for(let j=1n;j<=3n;j++){
let C4=4n*N*U+j*G,dist=4n*LP-C4,P=[16n*B*Q*Q,16n*B*Q*Q+dist*dist];
let a=(4n*N*U-C4)*1000n+(C4+4n*N*(s-Lg))*t,d=4n*Q*t,x=-a;
let tail=x>0n?[24n*d**4n,24n*d**4n+24n*x*d**3n+12n*x*x*d*d+4n*x**3n*d+x**4n]:one;
let c=[P[0]*tail[1]+(P[1]-P[0])*tail[0],P[1]*tail[1]];
if(lt(c,best)){best=c;w={j,P,tail,log:[a,d]};}
}
let r=therm.find(x=>x.N===C.N&&x.open===C.open&&x.k===row.k&&x.T===t+"/1000");
if(!r||Number(r.x)!==xi||!eq([s,Q],read(r.S))||!eq(best,read(r.cap))||up(best)!==BigInt(r.capUp)||(!w)!==(!r.w))throw Error("thermal "+JSON.stringify(r));if(w&&(r.w.cut!==w.j+"/4"||!eq(w.P,read(r.w.P))||!eq(w.tail,read(r.w.tail))||!eq(w.log,read(r.w.logtail))))throw Error("w");tstrict+=lt(best,one)?1:0;thermal.push({N:C.N,open:C.open,k:row.k,T:r.T,capUp:String(up(best))});}
}}
return {nstrict,tstrict,ground,thermal};
}