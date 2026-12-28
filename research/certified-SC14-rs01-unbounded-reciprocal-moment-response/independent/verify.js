function audit(an,prior,rows){
const S=10n**36n, T=10n**12n, ceil=(n,d)=>{if(n<0n||d<=0n)throw Error("positive");return (n+d-1n)/d},sqrt=n=>{let l=0n,r=1n;while(r*r<n)r*=2n;while(r-l>1n){let m=(r+l)/2n;if(m*m<n)l=m;else r=m}return n===0n?0n:r};
let modes=[];for(let s=0;s<2;s++)for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++)modes.push({s,p:[x,y,z],k:x*x+y*y+z*z});
let lookup=new Map(modes.map((m,i)=>[[m.s,...m.p].join(),i])),bits=modes.map((_,i)=>1n<<BigInt(i)),parity=w=>{let p=1n;while(w){w&=w-1n;p=-p}return p},hf=modes.reduce((w,m,i)=>w+(m.k<=1?bits[i]:0n),0n);
let norm=A=>[...A.values()].reduce((s,v)=>s+v*v,0n),result=[];
for(let [i,ref] of prior.rows.filter(x=>x.r10===1).entries()){
const q=ref.q, Q=BigInt(q.reduce((s,x)=>s+x*x,0)),spin=ref.spin,run=(A,adj,comm)=>{let B=new Map;for(let [w,c] of A)for(let t=0;t<modes.length;t++){let m=modes[t];if(w&bits[t])continue;let f=lookup.get([m.s,...m.p.map((x,k)=>x+(adj?1:-1)*q[k])].join());if(f===undefined||!(w&bits[f]))continue;let u=w^bits[f],v=u|bits[t],sg=parity(w&(bits[f]-1n))*parity(u&(bits[t]-1n));if(spin&&m.s)sg=-sg;if(comm)sg*=BigInt((adj?-1:1)*(m.k-modes[f].k));B.set(v,(B.get(v)||0n)+c*sg)}for(let [w,c] of B)if(!c)B.delete(w);return B};
let h=new Map([[hf,1n]]),o=run(h,false,false),c=run(h,false,true),oo=run(o,true,false),cc=run(c,true,true),W0=norm(o),A0=norm(c),V=norm(oo)-W0*W0,V2=norm(cc)-A0*A0;
let ar=an.rows.find(x=>x.r10===1),p=BigInt(ar.p)*10n**18n,e=S-p,kL=BigInt(an.scalar.kap[0])*10n**12n,kU=BigInt(an.scalar.kap[1])*10n**12n,U=BigInt(ar.U),d=(BigInt(ref.sectorFloor)/10n**6n>BigInt(ar.B)?BigInt(ref.sectorFloor)/10n**6n:BigInt(ar.B))-U,old=BigInt(ref.sectorUpper)*10n**18n;
let K=ceil(2n*(U-2n*355492819450931n)*S*S,T*kL),Ke=K-12n*p;
let W=W0*S+(196n-W0)*e+2n*sqrt(V*e*S),m1=14n*Q*kL,m2dim=A0*p+2n*sqrt(V2*e*S)+196n*Q*Q*e+ceil(56n*Q*Ke,3n),m2=ceil(m2dim*kU*kU,S*S),R=m1*T-d*W,J=m2*T*T-d*m1*T;
if(R<=0n||J<=d*R)throw Error("guard");
let b=BigInt(rows[i].result.b0),bound=ceil(2n*(W*b*b-2n*R*b+J)*T,14n*d*b*b),opt=ceil(2n*(W*J-R*R)*T,14n*d*J),wc=ceil(2n*W*T,14n*d),fs=ceil(2n*14n*Q*kU*T*T,14n*d*d);
let r=rows[i].result;if(W0!=rows[i].h.w||A0!=rows[i].h.m2||V!=rows[i].h.v||V2!=rows[i].h.v2||o.size!=rows[i].h.o||c.size!=rows[i].h.co||oo.size!=rows[i].h.oo||cc.size!=rows[i].h.cco||oo.get(hf)!==W0||cc.get(hf)!==A0)throw Error("CAR");
if(bound>BigInt(r.upper)*10n**6n||wc>BigInt(r.Wcap)*10n**6n||fs>BigInt(r.fsum)*10n**6n||K>BigInt(r.Kmax)*10n**6n||m2>BigInt(r.M2)*10n**6n)throw Error("enclosures");
let gain=(old-bound)*1000000n/old,vs=(wc-bound)*1000000n/wc;if(gain!=r.improve||vs!=r.vsW)throw Error("gate");
result.push({q,spin,W0,A0,V,V2,K,Ke,W,m1,m2dim,m2,b,R,J,bound,opt,wc,fs,gain,vs,counts:[o.size,c.size,oo.size,cc.size]})
}
return JSON.parse(JSON.stringify(result,(_,v)=>typeof v==="bigint"?String(v):v))
}
// audit(anchors,priorRows,authorRows); results are 10^36 scaled for dimensional bounds, b,d 10^12.
