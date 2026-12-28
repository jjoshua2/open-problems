
function independent(){
const F=10n**30n,den=F*F,T=10n**12n,E=-12580281579225n*den/T;
const poly=x=>x*x*x-F*x*x-2n*F*F*x+F**3n;
let low=17n*F/10n;for(let p=F/10n;p>=1n;p/=10n)for(let i=0;i<9&&poly(low+p)<0n;i++)low+=p;
let high=low+1n;if(poly(low)>=0n||poly(high)<=0n)throw Error('root bracket');
const shell=x=>[2n*den,x*F,x*x-2n*den,x*x-x*F-den],lo=shell(low),hi=shell(high),sym=k=>Math.min(k,14-k),eL=[],eU=[];for(let k=0;k<14;k++){let j=sym(k);if(j<=3){eL.push(-hi[j]);eU.push(-lo[j])}else{eL.push(lo[7-j]);eU.push(hi[7-j])}}
let masks=Array.from({length:16384},(_,i)=>null),list=Array.from({length:15},()=>[]);masks[0]={n:0,k:0,a:0n,b:0n};for(let w=1;w<16384;w++){let v=w&-w,i=31-Math.clz32(v),m=masks[w^v],s={w,n:m.n+1,k:(m.k+i)%14,a:m.a+eL[i],b:m.b+eU[i]};masks[w]=s;list[s.n].push(s)}
let census={};for(let [nu,nd]of [[4,4],[5,3],[6,2]]){let rows=Array.from({length:14},()=>({count:0,minL:null,minU:null,P:[],qL:null,ambig:0}));for(let a of list[nu])for(let b of list[nd]){let k=(a.k+b.k)%14,x=a.a+b.a,y=a.b+b.b,r=rows[k];r.count++;if(r.minL===null||x<r.minL)r.minL=x;if(r.minU===null||y<r.minU)r.minU=y;if(x<E){r.P.push([a.w,b.w,x,y]);if(y>=E)r.ambig++}else if(r.qL===null||x<r.qL)r.qL=x}census[nu+':'+nd]=rows}
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b===0n)throw Error('zero denominator');if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),D=(a,b)=>R(a[0]*b[1],a[1]*b[0]),floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ceil=(a,b)=>-floor(-a,b);
function moves(w){let out=Array.from({length:14},()=>[]);for(let i=0;i<14;i++)if(w&(1<<i)){for(let j=0;j<14;j++)if(j===i||!(w&(1<<j))){let mask=j===i?w:w^(1<<i)^(1<<j),sign=1;for(let z=Math.min(i,j)+1;z<Math.max(i,j);z++)if(w&(1<<z))sign=-sign;out[(j-i+14)%14].push([mask,sign])}}return out}
let mc=new Map;function mv(w){if(!mc.has(w))mc.set(w,moves(w));return mc.get(w)}
const id=(a,b)=>a*16384+b;
function action(a,b){let U=mv(a),V=mv(b),r=new Map,vis=0;for(let d=0;d<14;d++)for(let [u,s]of U[d])for(let [v,t]of V[(14-d)%14]){let k=id(u,v);r.set(k,(r.get(k)||0)+s*t);vis++}return{r,vis}}
function determinant(a){let n=a.length;if(n===0)return R(1);let z=R(0);for(let j=0;j<n;j++){let b=a.slice(1).map(row=>row.filter((_,k)=>k!==j));z=A(z,M(j%2?N(a[0][j]):a[0][j],determinant(b)))}return z}
function pivots(A){let out=[],d=R(1);for(let i=1;i<=A.length;i++){let e=determinant(A.slice(0,i).map(r=>r.slice(0,i)));let p=D(e,d);out.push(p);if(p[0]<=0n)return{pass:false,piv:out};d=e}return{pass:true,piv:out}}
let scalar={},weighted={};for(let key of ["4:4","5:3"]){let nu=+key[0],nd=+key[2];scalar[key]=[];weighted[key]=[];for(let [k,row]of census[key].entries()){let P=row.P,n=P.length,gap=row.qL-E,rec={k,count:row.count,free:[floor(row.minL*T,den),ceil(row.minU*T,den)],freePass:row.minL>=E,oldPass:floor(row.minL*T,den)>=-11981328383718n+50000000000n,pairedPass:floor(row.minL*T,den)>=-12558853007797n+50000000000n,P:n,Qfloor:floor(row.qL*T,den)};
if(!n){scalar[key].push(rec);weighted[key].push({k,P:n,pass:"free"});continue}if(gap<=0n||row.ambig)throw Error('partition');let ids=new Map(P.map((p,i)=>[id(p[0],p[1]),i])),Z=Array.from({length:n},()=>Array(n).fill(0)),children=new Map,vis=0,links=0;
for(let [i,p]of P.entries()){let a=action(p[0],p[1]);vis+=a.vis;for(let [w,v]of a.r.entries()){if(!v)continue;if(ids.has(w)){Z[ids.get(w)][i]=v;continue}if(!children.has(w))children.set(w,Array(n).fill(0));children.get(w)[i]=v;links++}}
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(Z[i][j]!==Z[j][i])throw Error('Hermitian');
let alpha=R(gap,gap+BigInt(Math.min(nu,nd))*den),matrix=Z.map((r,i)=>r.map((x,j)=>A(M(alpha,R(x,14)),i===j?R(P[i][2]-E,den):R(0)))),sp=pivots(matrix);scalar[key].push({...rec,alpha,piv:sp.piv,D:Z,pass:sp.pass});
let W=Z.map((r,i)=>r.map((z,j)=>A(R(z,14),i===j?R(P[i][2]-E,den):R(0)))),groups=new Set;
for(let [w,v]of children){let x=masks[Math.floor(w/16384)],y=masks[w%16384],d=x.a+y.a-E;if(d<=0n||(x.k+y.k)%14!==k)throw Error('Q denominator or momentum');groups.add(String(d));for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(v[i]&&v[j])W[i][j]=S(W[i][j],R(BigInt(v[i]*v[j])*den,196n*d))}
let wp=pivots(W);weighted[key].push({k,P:n,vis,links,childCount:children.size,groups:groups.size,D:Z,mat:W,piv:wp.piv,pass:wp.pass})}}
let a=weighted["4:4"][0].mat,b=weighted["5:3"][0].mat,M02=determinant([a[0],a[3]].map(r=>[r[0],r[3]]));if(a[0][0][0]<=0n||M02[0]<=0n||b[0][0][0]<=0n)throw Error('minmax');
const tripUp=[0,1,13,2,12],tripDn=[0,1,13],sing=[0,1,13,2],word=a=>a.reduce((w,x)=>w|(1<<x),0),tu=masks[word(tripUp)],td=masks[word(tripDn)],si=masks[word(sing)],trip=[floor((14n*(tu.a+td.a)+15n*den)*T,14n*den),ceil((14n*(tu.b+td.b)+15n*den)*T,14n*den)],paired=[floor((28n*si.a+16n*den)*T,14n*den),ceil((28n*si.b+16n*den)*T,14n*den)];
if(tripDn.some(k=>!tripUp.includes(k))||(tu.k+td.k)%14!==0)throw Error('highest weight');
let highSpin=census["6:2"].reduce((s,r)=>s===null||r.minL<s?r.minL:s,null);
return JSON.parse(JSON.stringify({census:{den,l:low,u:high,E0:E,eL,eU,out:census},scalar,weighted,checks:{M02:M02,M01:a[0][0],M11:b[0][0],trip,paired,highSpinFloor:floor(highSpin*T,den),tripMomentum:(tu.k+td.k)%14,pairedK:2*si.k%14}},(_,v)=>typeof v==="bigint"?String(v):v))
}

function symChecks(){
const z=Array(14).fill(null).map((_,k)=>{let a=Array(14).fill(0n);a[k]=1n;return a});
function reduce(a){a=a.slice();for(let k=a.length-1;k>=6;k--){let c=a[k];for(let j=0;j<6;j++)a[k-6+j]+=c*(j%2===0?-1n:1n)}return a.slice(0,6)}
const add=(a,b)=>a.map((x,i)=>x+b[i]);let ortho=0,graph=0;for(let k=0;k<14;k++)for(let l=0;l<14;l++){let a=Array(14).fill(0n);for(let j=0;j<14;j++)a[(14+(j*(k-l)%14))%14]++;let r=reduce(a);if(r.some((v,i)=>v!==(i===0&&k===l?14n:0n)))throw Error('Fourier');ortho++;
let x=reduce(add(z[(k*(l+1))%14],z[(k*(l+13))%14]));let y=reduce(add(z[(k*l+k)%14],z[(k*l+14-k)%14]));if(x.some((v,i)=>v!==y[i]))throw Error('graph');graph++}
function op(w,k,c){if(!!(w&(1<<k))===c)return null;let n=0;for(let i=0;i<k;i++)if(w&(1<<i))n++;return[w^(1<<k),n%2?-1:1]}
let up=[0,1,13,2,12],dn=[0,1,13],w=up.reduce((a,b)=>a|(1<<b),0)+dn.reduce((a,b)=>a|(1<<(14+b)),0);function ladder(w,raise){let out=[];for(let k=0;k<14;k++){let t=op(w,raise?14+k:k,false);if(!t)continue;let u=op(t[0],raise?k:14+k,true);if(u)out.push([u[0],u[1]*t[1]])}return out}
let raised=ladder(w,true),lowered=ladder(w,false),back=new Map;for(let [v,s] of lowered)for(let [z,t]of ladder(v,true))back.set(z,(back.get(z)||0)+s*t);if(raised.length||lowered.length!==2||back.size!==1||back.get(w)!==2)throw Error('S1 identity');let p=[0,1,13,2].reduce((a,b)=>a|(1<<b),0),paired=p+(p<<14);if(ladder(paired,true).length||ladder(paired,false).length)throw Error('paired singlet');return {ortho,graph,highestWeight:w,raised,lowered,back:[...back],pairedSpinZero:true}
}

console.log(JSON.stringify({peer:independent(),symmetry:symChecks()},null,2));
