'use strict';
function verify(D,expected){
 const B=x=>x.map(BigInt),C=(a,b)=>{let d=a[0]*b[1]-b[0]*a[1];return d<0n?-1:d>0n?1:0},one=[1n,1n],old=D.old.filter(r=>r.C).map(r=>({t:B(r.T),c:B(r.C)})),nw=D.newrows.filter(r=>r.C).map(r=>{let[a,b]=B(r.C);return{t:B(r.T),c:[(a+b-1n)/b,1n]}});
 function eq(a,b){if(C(a,B(b))!==0)throw Error('exact mismatch');}
 function cap(t,c,T,d){return[c[0]*t[0]**BigInt(d),c[1]*(t[1]*BigInt(T))**BigInt(d)];}
 const cutoff=[599n,100n];if(C(B(D.old[0].A),one)<=0||C(B(D.old[0].T),cutoff)!==0)throw Error('old cutoff');
 for(const r of D.newrows.filter(r=>r.C))if(C(B(r.A3),one)>=0||C(B(r.X),one)>=0)throw Error('invalid Teff');
 for(const [i,r]of expected.asym.entries()){const x=nw[i];eq(x.t,r.Teff);eq(x.c,r.Cceil);
  function good(d){let h=BigInt(d);return x.c[0]*(x.t[0]*cutoff[1])**h < x.c[1]*(x.t[1]*cutoff[0])**h}
  let lo=0,hi=1;while(!good(hi))hi*=2;while(hi-lo>1){let m=(lo+hi)>>1;if(good(m))hi=m;else lo=m}
  if(hi!==r.firstDominatesAllOld||good(hi-1))throw Error('crossover');
 }
 let wc=0,ws=0,all=0,j=0;
 for(let T of [8,10,12])for(let d of [0,10,25,50,60,75,100,150,200,300,400,500,568,569,600,700]){
  let r=expected.rows[j++];eq([BigInt(T),1n],r.T);if(r.d!==d)throw Error('grid');
  let A=old.map(x=>cap(x.t,x.c,T,d)),B1=nw.map(x=>cap(x.t,x.c,T,d));const idx=z=>z.reduce((i,x,k)=>C(x,z[i])<0?k:i,0),i=idx(A),k=idx(B1);eq(old[i].t,r.oldTeff);eq(nw[k].t,r.newTeff);let a=A[i],b=B1[k],min=(a,b)=>C(a,b)<0?a:b,charge=[21n,25n],spin=[3n,5n],ac=min(a,charge),bc=min(ac,b),as=min(a,spin),bs=min(as,b);eq(ac,r.oldCharge);eq(bc,r.newCharge);eq(as,r.oldSpin);eq(bs,r.newSpin);
  const ck=C(bc,ac)<0,sk=C(bs,as)<0,allk=C(b,cap(cutoff,one,T,d))<0;if(ck!==r.strictCharge||sk!==r.strictSpin||allk!==r.allOldDominance)throw Error('boolean mismatch');wc+=ck;ws+=sk;all+=allk;
 }
 if(j!==expected.rows.length||wc!==35||ws!==35)throw Error('counts');
 return {rows:j,strictCharge:wc,strictSpin:ws,allOldDominance:all,nonwins:j-wc,asym:expected.asym}
}

// Call verify(JSON.parse(dependencies),JSON.parse(expected)) with exact immutable old/new rows.
