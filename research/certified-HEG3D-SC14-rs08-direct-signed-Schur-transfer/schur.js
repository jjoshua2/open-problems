function schur(R=4,r=7n,E=21216504409012n,s=30n,Lnum=-794801n,Lden=500000n){
const F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>a/b+(a>0n&&a%b?1n:0n),D=10n**12n,k0=130773167904650n,v0l=819303063920n,v0u=819303063925n,self0=-51120767329625n;
const k=F(k0,r*r),vl=F(v0l,r),vu=C(v0u,r),self=F(self0,r),a=F((s-r)*k,s),b=F(s*Lnum*D,r*Lden),dK=K=>a*BigInt(K)+b-E;
if(dK(14)<=0n)throw Error("Q14"); 
const norm=x=>x.reduce((s,y)=>s+y*y,0),sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),pk=a=>a.join(",");
let small=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(x*x+y*y+z*z<=2)small.push([x,y,z]);
let halves=[];function choose(i,out,K,mom){if(out.length===7){halves.push({out:out.slice(),K,mom});return}for(let j=i;j<=small.length-(7-out.length);j++){let x=small[j],kk=K+norm(x);if(kk<=7)choose(j+1,[...out,x],kk,add(mom,x))}}choose(0,[],0,[0,0,0]);
let sectors=new Map;for(const x of halves)for(const y of halves)if(x.K+y.K===13){let m=add(x.mom,y.mom),key=pk(m);if(!sectors.has(key))sectors.set(key,[]);sectors.get(key).push([x.out,y.out])}
if(halves.length!==73||sectors.size!==38||[...sectors.values()].reduce((sum,x)=>sum+x.length,0)!==144)throw Error("census");
const results=[];
const scale=1n;
const tails=()=>{let t=0n;for(let m=BigInt(R);m<=64n;m++){let den=dK(13n+2n*m*m-6n*m);if(den<=0n)throw Error("tail");t+=C(91n*vu*vu*(24n*m*m+2n),m**4n*den)}if(2n*dK(13n+2n*65n**2n-6n*65n)<a*65n**2n)throw Error("tail integral guard");return t+C(91n*vu*vu*52n,3n*a*64n**3n)}
let t=tails();
for(let sh of ["2,1,0","1,1,1","1,0,0"]){
let raw=sectors.get(sh),B=2*R+1,size=B**3,orb=[];for(let spin=0;spin<2;spin++)for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++)orb.push({p:[x,y,z],s:spin,n:x*x+y*y+z*z});
const enc=(p,s)=>s*size+(p[0]+R)*B*B+(p[1]+R)*B+p[2]+R,states=raw.map(x=>x.flatMap((u,s)=>u.map(p=>enc(p,s))).sort((a,b)=>a-b)),pack=a=>String.fromCharCode(...a),Pmap=new Map(states.map((a,i)=>[pack(a),i])),dim=states.length;
let diag=[],hlo=Array.from({length:dim},()=>Array(dim).fill(0n)),hhi=Array.from({length:dim},()=>Array(dim).fill(0n)),child=new Map,links=0,inner=0;
for(let j=0;j<dim;j++){
let A=states[j],occ=new Set(A),sumK=A.reduce((s,i)=>s+orb[i].n,0);if(sumK!==13)throw Error("K");let dd=k*13n+self;
for(let i=0;i<14;i++)for(let j2=i+1;j2<14;j2++)if(orb[A[i]].s===orb[A[j2]].s)dd-=C(vu,BigInt(norm(sub(orb[A[i]].p,orb[A[j2]].p))));diag.push(dd);
for(let i=0;i<14;i++)for(let z0=i+1;z0<14;z0++){let p=orb[A[i]],q=orb[A[z0]],rest=A.filter((_,z)=>z!==i&&z!==z0);
for(let x=-R-p.p[0];x<=R-p.p[0];x++)for(let y=-R-p.p[1];y<=R-p.p[1];y++)for(let z=-R-p.p[2];z<=R-p.p[2];z++){
let d=[x,y,z],u=add(p.p,d),w=sub(q.p,d);if(w.some(k=>Math.abs(k)>R))continue;
let ou=enc(u,p.s),ow=enc(w,q.s);if(ou>=ow||occ.has(ou)||occ.has(ow))continue;
let d1=norm(d),d2=norm(sub(u,q.p));if(!d1||p.s===q.s&&!d2)throw Error("den");
let n=p.s===q.s?d2-d1:1,den=p.s===q.s?d1*d2:d1;if(!n)continue;
let sign=(i+z0-1)%2?-1:1;let R2=rest.slice();for(let c of [ow,ou]){let at=R2.findIndex(a=>a>c);if(at<0)at=R2.length;if(at%2)sign=-sign;R2.splice(at,0,c)}
n*=sign;let key=pack(R2),pidx=Pmap.get(key);
if(pidx!==undefined){if(pidx===j)throw Error("internal diagonal");let N=BigInt(n),D0=BigInt(den);hlo[j][pidx]=F(N*(N>0n?vl:vu),D0);hhi[j][pidx]=C(N*(N>0n?vu:vl),D0);inner++;continue}
let ck=13-p.n-q.n+norm(u)+norm(w);if(ck<15||ck%2!==1)throw Error("Q parity");
let t=child.get(key);if(!t){t=[ck,[]];child.set(key,t)}if(t[0]!==ck||t[1].some(a=>a[0]===j))throw Error("duplicate");t[1].push([j,n,den]);links++;
}}
}
let glo=Array.from({length:dim},()=>Array(dim).fill(0n)),ghi=Array.from({length:dim},()=>Array(dim).fill(0n));
for(let [K,vals] of child.values()){let den=dK(K);if(den<=0n)throw Error("Q denominator");for(let l=0;l<vals.length;l++){let [i,n,dd]=vals[l];for(let l2=l;l2<vals.length;l2++){let [j,m,ee]=vals[l2],p=vu*vu*BigInt(n*m),q=den*BigInt(dd*ee),lo=F(p,q),hi=C(p,q);glo[i][j]+=lo;ghi[i][j]+=hi;if(i!==j){glo[j][i]+=lo;ghi[j][i]+=hi}}}}
let mat=Array.from({length:dim},()=>Array(dim).fill(0n)),rad=Array(dim).fill(0n),tail=BigInt(dim)*t;
for(let i=0;i<dim;i++)for(let j=0;j<dim;j++)if(i===j)mat[i][i]=diag[i]-E-ghi[i][i]-tail;else{
if(hlo[i][j]!==hlo[j][i]||hhi[i][j]!==hhi[j][i])throw Error("hermitian");
let lo=hlo[i][j]-ghi[i][j],hi=hhi[i][j]-glo[i][j],mid=F(lo+hi,2n),radius=hi-mid>mid-lo?hi-mid:mid-lo;
mat[i][j]=mid;rad[i]+=radius}
for(let i=0;i<dim;i++)mat[i][i]-=rad[i];
let gersh=mat.map((row,i)=>row[i]-row.reduce((s,x,j)=>s+(i===j?0n:x>0n?x:-x),0n));
let M=mat.map(row=>row.slice()),last=1n,pivots=[],pass=true;
for(let i=0;i<dim;i++){let p=M[i][i];pivots.push(p);if(p<=0n){pass=false;break;}for(let j=i+1;j<dim;j++)for(let l=i+1;l<dim;l++){let num=M[j][l]*p-M[j][i]*M[i][l];if(num%last)throw Error("Bareiss exact");M[j][l]=num/last}last=p;}
results.push({sh,dim,R,links,children:child.size,inner,tail:String(tail),diag:diag.map(String),hlo:hlo.map(row=>row.map(String)),hhi:hhi.map(row=>row.map(String)),glo:glo.map(row=>row.map(String)),ghi:ghi.map(row=>row.map(String)),rad:rad.map(String),mat:mat.map(row=>row.map(String)),gersh:gersh.map(String),pivots:pivots.map(String),pass});
}
return {r:String(r),s:String(s),R,E:String(E),k:String(k),a:String(a),b:String(b),Q14:String(dK(14)),Q15:String(dK(15)),vl:String(vl),vu:String(vu),self:String(self),results}
}