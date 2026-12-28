function hist(R){
const B=8192,ks=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(x*x+y*y+z*z<=1)ks.push([x,y,z]);
let O=new Map,S=new Map,U=new Map,nop=0,ns=0,add=(m,k)=>m.set(k,(m.get(k)||0)+1);
for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let d=x*x+y*y+z*z;if(d)add(U,d)}
for(let sp=0;sp<2;sp++)for(let tp=sp;tp<2;tp++)for(let i=0;i<7;i++)for(let j=0;j<7;j++){if(sp===tp&&i>=j)continue;let [ax,ay,az]=ks[i],[bx,by,bz]=ks[j],K0=12-ax*ax-ay*ay-az*az-bx*bx-by*by-bz*bz;
for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let p0=ax+x,p1=ay+y,p2=az+z,r0=bx-x,r1=by-y,r2=bz-z,pp=p0*p0+p1*p1+p2*p2,rr=r0*r0+r1*r1+r2*r2;if(pp<=1||rr<=1)continue;let K=K0+pp+rr,d=x*x+y*y+z*z;if(K<14||K%2||K>=B||d>=B||!d)throw Error("K");if(sp!==tp){add(O,K*B+d);nop++}else if(p0!==r0||p1!==r1||p2!==r2){let e=(r0-ax)**2+(r1-ay)**2+(r2-az)**2;if(!e||e>=B)throw Error("e");add(S,K*B*B+Math.min(d,e)*B+Math.max(d,e));ns++}}}
let op=[...O].sort((a,b)=>a[0]-b[0]).map(([x,c])=>[Math.floor(x/B),x%B,c]),same=[...S].sort((a,b)=>a[0]-b[0]).map(([x,c])=>{if(c%2)throw Error("species");return[Math.floor(x/(B*B)),Math.floor(x/B)%B,x%B,c/2]}),univ=[...U].sort((a,b)=>a[0]-b[0]);return{R,nop,ns,op,same,univ}
}return hist;