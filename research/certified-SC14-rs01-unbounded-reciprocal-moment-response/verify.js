function hf(q,spin){
let orb=[],n2=x=>x.reduce((s,v)=>s+v*v,0),key=(v,s)=>v.join(",")+":"+s;for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++)for(let z=-3;z<=3;z++)for(let s=0;s<2;s++)orb.push({v:[x,y,z],s,K:x*x+y*y+z*z});let idx=new Map(orb.map((a,i)=>[key(a.v,a.s),i])),hf=orb.map((a,i)=>a.K<=1?i:-1).filter(i=>i>=0),mask=a=>a.join(","),add=(m,a,c)=>{let k=mask(a);m.set(k,(m.get(k)||0n)+c);if(m.get(k)===0n)m.delete(k)},apply=(A,rev,com)=>{let B=new Map;for(let [s,c]of A){let a=s.split(",").map(Number);for(let [j,t]of a.entries()){let old=orb[t],v=old.v.map((x,l)=>x+(rev?-q[l]:q[l])),y=idx.get(key(v,old.s));if(y===undefined)throw Error("orb");if(a.includes(y))continue;let b=a.filter((_,i)=>i!==j),k=0;while(k<b.length&&b[k]<y)k++;b.splice(k,0,y);let sc=(j+k)%2?-1n:1n;if(spin&&old.s)sc=-sc;if(com)sc*=BigInt((rev?-1:1)*(orb[y].K-old.K));add(B,b,c*sc)}}return B};
let h=new Map([[mask(hf),1n]]),o=apply(h,false,false),co=apply(h,false,true),oo=apply(o,true,false),cco=apply(co,true,true),norm=m=>[...m.values()].reduce((a,x)=>a+x*x,0n),w=norm(o),m2=norm(co),v=norm(oo)-w*w,v2=norm(cco)-m2*m2;
if(oo.get(mask(hf))!==w||cco.get(mask(hf))!==m2)throw Error("adjoint");return{q,spin,o:o.size,co:co.size,oo:oo.size,cco:cco.size,w:String(w),v:String(v),m2:String(m2),v2:String(v2)}
}
function calc(h,an,ref){
const S=10n**30n,T=10n**12n,F=10n**18n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),rt=n=>{if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let z=(x+n/x)/2n;if(z>=x)return x;x=z}},ru=(a,b)=>{let x=rt(a/b);return x*x*b===a?x:x+1n};
let kL=BigInt(an.scalar.kap[0])*10n**6n,kU=BigInt(an.scalar.kap[1])*10n**6n,ar=an.rows.find(x=>x.r10===1),U=BigInt(ar.U),p=BigInt(ar.p)*10n**12n,e=S-p,q2=BigInt(h.q.reduce((a,x)=>a+x*x,0)),d0=BigInt(ar.B)-U,sector=BigInt(ref.sectorFloor),d1=fl(sector,10n**6n)-U,d=d0>d1?d0:d1;
let Kmax=ce(2n*(U-2n*355492819450931n)*S*S,T*kL),Ket=Kmax-12n*p;
let W=BigInt(h.w)*S+(196n-BigInt(h.w))*e+2n*ru(BigInt(h.v)*e*S,1n);
let a=BigInt(h.m2);if(14n*(14n*q2*q2+16n*q2)<a||196n<BigInt(h.w)||Ket<0n)throw Error('monotone guard');let M2dim=ce(a*p+2n*ru(BigInt(h.v2)*e*S,1n)+14n*(14n*q2*q2*e+ce(4n*q2*Ket,3n)),1n),M2=ce(M2dim*kU*kU,S*S),M1=14n*q2*kL,M1u=14n*q2*kU;
let b0=ce((M2*T-d*M1)*T,M1*T-d*W);if(M1*T<=d*W||b0<=d)throw Error("robust majorant");
let num=M2*T*T-(2n*b0+d)*M1*T+(b0*b0+2n*d*b0)*W,den=d*b0*b0,upper=ce(2n*num*T,14n*den),Wcap=ce(2n*W*T,14n*d),fsum=ce(2n*M1u*T*T,14n*d*d),old=BigInt(ref.sectorUpper)*10n**12n,improve=fl((old-upper)*1000000n,old),vsW=fl((Wcap-upper)*1000000n,Wcap);
return JSON.parse(JSON.stringify({q:h.q,spin:h.spin,Kmax,Ket,p,d,W,M1,M1u,M2dim,M2,b0,upper,Wcap,fsum,old,improve,vsW},(_,v)=>typeof v==="bigint"?String(v):v))
}
const fs=require("fs"),[an,r]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,"utf8")));console.log(JSON.stringify(r.rows.filter(x=>x.r10===1).map(x=>{let h=hf(x.q,x.spin);return {h,result:calc(h,an,x)}}),null,2));
