
function periodicGeometry(){
 const L=24,base=2**L,masks=[];for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)masks.push((1<<i)|(1<<j));masks.sort((a,b)=>a-b);
 function rot(mask,d){let sites=[];for(let i=0;i<L;i++)if(mask>>i&1)sites.push((i+d)%L);return{mask:(1<<sites[0])|(1<<sites[1]),sign:sites[0]>sites[1]?-1:1}}
 function parity(mask){let n=0;while(mask){mask&=mask-1;n++}return n&1}
 function hop(mask,from,to){if(!(mask>>from&1)||(mask>>to&1))return null;let y=mask^(1<<from),sign=(parity(mask&((1<<from)-1))+parity(y&((1<<to)-1)))&1?-1:1;return{mask:y|(1<<to),sign}}
 let transChecks=0,carChecks=0,wrapNegative=0;for(let m of masks){let x=m,s=1;for(let d=0;d<=24;d++){let a=rot(m,d);if(a.mask!==x||a.sign!==s)throw Error("translation power");if(a.sign<0)wrapNegative++;transChecks++;for(let i=0;i<L;i++)for(let step of [-1,1]){let j=(i+step+L)%L,r=hop(m,i,j);if(!r)continue;let b=rot(r.mask,d),r2=hop(a.mask,(i+d)%L,(j+d)%L);if(!r2||r2.mask!==b.mask||r.sign*b.sign!==a.sign*r2.sign)throw Error("CAR covariant");carChecks++}
 let next=rot(x,1);x=next.mask;s*=next.sign}if(rot(m,24).mask!==m||rot(m,24).sign!==1)throw Error("T24")}
 let seam=[];for(let d=0;d<=12;d++){let target=new Set;for(let a of masks)for(let b of masks)target.add(rot(a,d).mask+base*rot(b,d).mask);let norm=0,crossHop=0,seamHop=0;for(let a of masks)for(let b of masks){if(target.has(a+base*b))norm++;for(let [spin,m]of [a,b].entries())for(let i=0;i<L;i++)for(let step of [-1,1]){let j=(i+step+L)%L,r=hop(m,i,j);if(!r)continue;let key=spin?a+base*r.mask:r.mask+base*b;if(target.has(key)){crossHop++;if(Math.abs(i-j)===23)seamHop++}}}if(seamHop)throw Error("seam present");if(d>=11&&(norm||crossHop))throw Error("zero overlap");seam.push({d,norm,crossHop,seamHop})}
 return{transChecks,carChecks,wrapNegative,seam}
}
