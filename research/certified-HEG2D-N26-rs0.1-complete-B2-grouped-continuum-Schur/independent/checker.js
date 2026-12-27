function build(){
const norm=([x,y])=>x*x+y*y,orb=[];for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++)if(norm([x,y])<=6)orb.push([x,y]);let species=[];
function walk(i,b,k,x,y){if(b.length===13){if(k<=30)species.push({b:[...b],k,x,y});return}if(k>30||orb.length-i<13-b.length)return;for(let j=i;j<orb.length;j++)walk(j+1,[...b,j],k+norm(orb[j]),x+orb[j][0],y+orb[j][1]);}
walk(0,[],0,0,0);const code=(x,y,s)=>2*((x+6)*13+y+6)+s;
let sectors=new Map,rep=new Map;for(let a of species)for(let b of species)if(a.k+b.k<=58){let key=(a.x+b.x)+','+(a.y+b.y);let ids=[...a.b.map(i=>code(...orb[i],0)),...b.b.map(i=>code(...orb[i],1))].sort((a,b)=>a-b);if(!sectors.has(key))sectors.set(key,[]);sectors.get(key).push(ids);}
let keys=(v)=>v.join(',');for(let [k,v]of sectors){let sh=k.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(',');if(!rep.has(sh))rep.set(sh,[]);rep.get(sh).push(k);}
const dec=z=>[Math.floor((z>>1)/13)-6,(z>>1)%13-6,z%2];for(let ks of rep.values()){let k=ks[0],ss=sectors.get(k);for(let swap=0;swap<2;swap++)for(let sx of [-1,1])for(let sy of [-1,1]){let f=([x,y,s])=>[sx*(swap?y:x),sy*(swap?x:y),s],q=f([...k.split(',').map(Number),0]).slice(0,2).join(','),tar=new Set(sectors.get(q).map(keys));if(tar.size!==ss.length||ss.some(a=>!tar.has(keys(a.map(z=>code(...f(dec(z)))).sort((a,b)=>a-b)))))throw Error('orbit');}}
return {orb,sectors,rep};}
function alternate(data,mom){
const S=10n**14n,B=10n**30n,E=116627n*S/100n,b=433888n*S/10000n,ceil=(x,y)=>x>=0n?(x+y-1n)/y:x/y,floor=(x,y)=>-ceil(-x,y),isqrt=x=>{let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(1){let q=(a+x/a)/2n;if(q>=a)return a;a=q}};
// independent pi Machin 16 atan(1/5)-4 atan(1/239); interval of scaled alternating terms
function atan(q){let l=0n,u=0n;for(let i=0;i<60;i++){let d=BigInt(2*i+1)*BigInt(q)**BigInt(2*i+1),z=B/d,c=ceil(B,d);if(i%2){l-=c;u-=z}else{l+=z;u+=c}}return[l,u+ceil(B,121n*BigInt(q)**121n)]}
let p=atan(5),q=atan(239),pi=[16n*p[0]-4n*q[1],16n*p[1]-4n*q[0]],kl=100n*pi[0]*S/(13n*B),ku=ceil(100n*pi[1]*S,13n*B),v=10n*S*B/(isqrt(26n*pi[1]*B)+1n),vu=ceil(10n*S*B,isqrt(26n*pi[0]*B)),a=kl*4n/5n,self=[-ceil(13n*3900264921n*vu,10n**9n),-13n*3900264920n*v/10n**9n];
if(a*59n+b<=E)throw Error('Q');const R=6,dec=z=>[Math.floor((z>>1)/13)-6,(z>>1)%13-6,z%2],enc=(x,y,s)=>2*((x+6)*13+y+6)+s,nn=([x,y])=>x*x+y*y,dist=(p,q)=>(p[0]-q[0])**2+(p[1]-q[1])**2;
const low=new Map;for(let p of data.orb)for(let s of [0,1])low.set(enc(...p,s),2**low.size);const states=data.sectors.get(mom),n=states.length,ks=states.map(A=>A.reduce((t,z)=>t+nn(dec(z)),0)),mask=A=>A.reduce((r,z)=>r+low.get(z),0),idx=new Map(states.map((A,i)=>[mask(A),i])),mat=()=>Array.from({length:n},()=>Array.from({length:n},()=>[0n,0n])),H=mat(),G=mat(),groups=new Map,ampcache=new Map,amp=d=>{if(!d)throw Error('q0');if(!ampcache.has(d)){let r=isqrt(BigInt(d)*B*B);ampcache.set(d,[v*B/(r+1n),ceil(vu*B,r)])}return ampcache.get(d)},sum=([a,b],[c,d])=>[a+c,b+d],minus=([a,b],[c,d])=>[a-d,b-c],neg=([a,b])=>[-b,-a];
for(let c=0;c<n;c++){let A=states[c],m=mask(A),K=ks[c];H[c][c]=[kl*BigInt(K)+self[0]-E,ku*BigInt(K)+self[1]-E];for(let i=0;i<26;i++)for(let j=i+1;j<26;j++){let p=dec(A[i]),q=dec(A[j]);if(p[2]===q[2])H[c][c]=minus(H[c][c],amp(dist(p,q)));let rest=m-low.get(A[i])-low.get(A[j]);if(!groups.has(rest))groups.set(rest,[]);groups.get(rest).push({c,p,q,i,j,A});}}
const gramCache=new Map,prod=(u,w,K)=>{let k=K+':'+u.join(',')+':'+w.join(',');if(!gramCache.has(k)){let v=[u[0]*w[0],u[0]*w[1],u[1]*w[0],u[1]*w[1]].sort((a,b)=>a<b?-1:a>b?1:0),d=a*BigInt(K)+b-E;if(d<=0n)throw Error('pole');gramCache.set(k,[floor(v[0],d),ceil(v[3],d)]);}return gramCache.get(k)};
let links=0,Q=0,tail=Array(n).fill(0n),tailCache=new Map,amp2=new Map,global=new Map;
function rowadd(mp,key,K,c,val){let r=mp.get(key);if(!r){r={K,cs:[]};mp.set(key,r)}if(r.K!==K||r.cs.some(x=>x[0]===c))throw Error('row');r.cs.push([c,val]);links++}
function contraction(rows){Q+=rows.size;for(let {K,cs}of rows.values())for(let [i,u]of cs)for(let [j,w]of cs)G[i][j]=sum(G[i][j],prod(u,w,K));}
function tailone(K,d){let key=K+':'+d;if(!tailCache.has(key)){let t=0n;for(let m=5n;m<=128n;m++){let den=a*(BigInt(K)+2n*m*m-BigInt(d)*m)+b-E;if(den<=0n)throw Error('tail');t+=ceil(8n*vu*vu,m*den)}if(a*(BigInt(K)+129n*129n-BigInt(d)*129n)+b-E<0n||258<=d)throw Error('tail onset');t+=ceil(4n*vu*vu,a*128n**2n);tailCache.set(key,t)}return tailCache.get(key);}
let maxGroup=0;
for(let [mk,g]of groups){let local=new Map;maxGroup=Math.max(maxGroup,g.length);for(let {c,p,q,i,j,A}of g){let rest=A.slice();rest.splice(j,1);rest.splice(i,1);let K=ks[c],d=0;while(d*d<4*dist(p,q))d++;tail[c]+=BigInt(g.length)*tailone(K,d);
for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++){let X=p[0]+q[0]-x,Y=p[1]+q[1]-y;if(Math.abs(X)>R||Math.abs(Y)>R)continue;let u=enc(x,y,p[2]),w=enc(X,Y,q[2]),same=p[2]===q[2];if(same&&u>=w||A.includes(u)||A.includes(w))continue;let dd=dist([x,y],p),ee=same?dist([x,y],q):-1;if(dd===ee)continue;let key=dd+':'+ee;if(!amp2.has(key))amp2.set(key,same?minus(amp(dd),amp(ee)):amp(dd));let val=amp2.get(key);
// explicit remove q after p; insert w then u by index, parity; no author basis ordering
let sgn=(i+j-1)&1,wi=0,ui=0;while(wi<rest.length&&rest[wi]<w)wi++;while(ui<rest.length&&rest[ui]<u)ui++;sgn^=(wi+ui+(w<u?1:0))&1;if(sgn)val=neg(val);
let lu=low.get(u),lw=low.get(w),kk=K-nn(p)-nn(q)+x*x+y*y+X*X+Y*Y;
if(lu!==undefined&&lw!==undefined){let mm=mk+lu+lw,hit=idx.get(mm);if(hit!==undefined){H[c][hit]=sum(H[c][hit],val);continue}rowadd(global,'L'+mm,kk,c,val);}
else if(lu===undefined&&lw===undefined){rowadd(local,Math.min(u,w)+':'+Math.max(u,w),kk,c,val);}
else {rowadd(global,'M'+(mk+(lu===undefined?lw:lu))+':'+(lu===undefined?u:w),kk,c,val);}
}}
contraction(local);}
contraction(global);
let err=Array(n).fill(0n),C=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<n;i++)for(let j=i;j<n;j++){let x=minus(H[i][j],G[i][j]),y=minus(H[j][i],G[j][i]),lo=x[0]>y[0]?x[0]:y[0],hi=x[1]<y[1]?x[1]:y[1];if(lo>hi)throw Error('sym');let mid=floor(lo+hi,2n),e=mid-lo>hi-mid?mid-lo:hi-mid;C[i][j]=C[j][i]=mid;err[i]+=e;if(i!==j)err[j]+=e}
for(let i=0;i<n;i++)C[i][i]-=err[i]+tail[i];
function pd(C){let A=C.map(r=>r.slice()),old=1n,piv=[];for(let s=0;s<n;s++){let v=A[s][s];if(v<=0n)throw Error('Not PD '+mom+' '+s);piv.push(v);for(let i=s+1;i<n;i++)for(let j=i;j<n;j++){let z=A[i][j]*v-A[i][s]*A[s][j];if(z%old)throw Error('div');A[i][j]=A[j][i]=z/old}old=v;}return piv;}
let piv=pd(C),min=piv.reduce((m,p,i)=>{let z=p/(i?piv[i-1]:1n);return z<m?z:m},10n**50n);
return {mom,n,links,Q,maxGroup,tail:tail.map(String),err:err.map(String),min:String(min),C:C.map(r=>r.map(String)),piv:piv.map(String),Qfloor:String(a*59n+b-E),constants:[kl,ku,v,vu,self[0],self[1],a,b,E].map(String)}}

const d=build(),s=JSON.parse(require("fs").readFileSync(process.argv[2],"utf8"));if(d.sectors.size!==137||d.rep.size!==23||[...d.sectors.values()].reduce((a,b)=>a+b.length,0)!==1425||s.groups.some(x=>d.sectors.get(x.k)?.length!==x.n))throw Error("complete census");let rows=s.summary.map(x=>{let r=alternate(d,x.p);if(r.links!==x.links||r.n!==x.dim||r.maxGroup!==x.maxGroup)throw Error("mismatch");return r});console.log(JSON.stringify(rows,null,2));
