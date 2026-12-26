function run(L,kind,t,ratio,seed,burn=256,samples=1024,thin=2,table,beta=0,cv='none',coef=0,qtab){
const g=2.2360679775,w=5,M=6,P=7,np=P**4,sinlog=Array.from({length:L},(_,x)=>x?Math.log(Math.sin(Math.PI*x/L)):0),lf=[0,0,Math.log(2),Math.log(6),Math.log(24),Math.log(120),Math.log(720)],logA=Array.from({length:3},(_,n)=>{let a=(g*n/w+.05)*(kind==="coherent"?t:1);return [a,Math.log(a),-a*a/2]}),pc=x=>{let a=0;while(x){x&=x-1;a++}return a},map=new Int16Array(256).fill(-1);let ie=0;for(let x=0;x<16;x++)if(pc(x)===2)for(let y=0;y<16;y++)if(pc(y)===2)map[x+16*y]=ie++;
let mod=x=>(x%L+L)%L,rand=(()=>{let x=seed>>>0;if(!x)throw Error("seed");return()=>{x^=x<<13;x^=x>>>17;x^=x<<5;return (x>>>0)/4294967296;}})(),A=[new Uint8Array(L),new Uint8Array(L)],m=new Uint8Array(L);
for(let s=0;s<2;s++){let k=Array.from({length:L},(_,i)=>i);for(let i=L-1;i>0;i--){let j=Math.floor(rand()*(i+1));[k[i],k[j]]=[k[j],k[i]]}for(let i=0;i<L/2;i++)A[s][k[i]]=1}
function occ(i){return A[0][i]+A[1][i]}
for(let i=0;i<L;i++){let u=rand(),q=table[occ(i)].map((v,j)=>Math.exp(2*v-lf[j])),cs=q.reduce((a,b)=>a+b,0);let z=u*cs,j=0;while(j<M&&z>q[j])z-=q[j++];m[i]=j;}
function win(i){let a=0,b=0,k=0,p=1;for(let j=0;j<4;j++){let u=mod(i+j);a|=A[0][u]<<j;b|=A[1][u]<<j;k+=p*m[u];p*=7}let e=map[a+16*b];return e<0?0:ratio[e*np+k]}
function affected(i,j){let a=[];for(let s of [i,j])if(s>=0)for(let k=0;k<4;k++){let u=mod(s-k);if(!a.includes(u))a.push(u)}return a}
function score(indices){let z=0;if(kind==="q")for(let i of indices)z+=win(i);return z*t/4}
function site(i){let n=occ(i);return table[n][m[i]]-lf[m[i]]/2+(n===2?beta:0)}
function logAll(){let z=0;for(let s=0;s<2;s++)for(let i=0;i<L;i++)if(A[s][i])for(let j=i+1;j<L;j++)if(A[s][j])z+=sinlog[j-i];for(let i=0;i<L;i++){z+=site(i);if(kind==="q")z+=t*win(i)/4;}return z}
let tries=0,accepts=0,types=[0,0,0],accepted=[0,0,0],errors=0,checkMax=0;
function electron(s,i,j,commit=false,check=false){
if(i===j||A[s][i]===A[s][j])return null;if(!A[s][i])[i,j]=[j,i];let v=0;for(let k=0;k<L;k++)if(k!==i&&A[s][k])v+=sinlog[Math.abs(j-k)]-sinlog[Math.abs(i-k)];let w=kind==="q"?affected(i,j):[],old=site(i)+site(j)+score(w),all=check?logAll():0;
A[s][i]=0;A[s][j]=1;let delta=v+site(i)+site(j)+score(w)-old;if(check){let err=Math.abs(logAll()-all-delta);checkMax=Math.max(checkMax,err);if(err>1e-9)throw Error("electron delta")}
let ok=commit&&Math.log(rand())<2*delta;if(!ok){A[s][i]=1;A[s][j]=0;}return {delta,ok}
}
function phonon(i,newm,commit=false,check=false){
if(newm<0||newm>M||newm===m[i])return null;let w=kind==="q"?affected(i,-1):[],old=site(i)+score(w),orig=m[i],all=check?logAll():0;m[i]=newm;let delta=site(i)+score(w)-old;if(check){let err=Math.abs(logAll()-all-delta);checkMax=Math.max(checkMax,err);if(err>1e-9)throw Error("phonon delta")}
let ok=commit&&Math.log(rand())<2*delta;if(!ok)m[i]=orig;return {delta,ok}
}
function move(check=false){let u=rand(),i=Math.floor(rand()*L),r,k;if(u<.45){k=0;r=electron(rand()<.5?0:1,i,(i+1)%L,true,check)}else if(u<.65){k=1;r=electron(rand()<.5?0:1,i,Math.floor(rand()*L),true,check)}else{k=2;r=phonon(i,m[i]+(rand()<.5?1:-1),true,check)}tries++;types[k]++;if(r?.ok){accepts++;accepted[k]++}}
function baseEnergy(){let E=0,leak=0;for(let i=0;i<L;i++){let n=occ(i);E+=w*m[i]+(n===2?1:0);for(let s=0;s<2;s++){let r=electron(s,i,(i+1)%L);if(r)E-=Math.exp(r.delta)}let p=phonon(i,m[i]+1);if(p)E-=g*n*Math.sqrt(m[i]+1)*Math.exp(p.delta);else if(m[i]===M)leak+=g*g*n*n*(M+1);p=phonon(i,m[i]-1);if(p)E-=g*n*Math.sqrt(m[i])*Math.exp(p.delta)}return [E,leak]}
function energy(){let [E,leak]=baseEnergy(),C=0;if(cv==='none')return [E,leak,C];let quant=x=>Math.sign(x)*Math.round(Math.abs(x)*1e6)/1e6,f=quant(E);
for(let i=0;i<L;i++){let n=occ(i),j=(i+1)%L;for(let s=0;s<2;s++){let r=electron(s,i,j);if(r){let a=A[s][i]?i:j,b=A[s][i]?j:i;A[s][a]=0;A[s][b]=1;let z=quant(baseEnergy()[0]);A[s][a]=1;A[s][b]=0;C-=Math.exp(r.delta)*(z-f)}}for(let dm of [-1,1]){let k=m[i],r=phonon(i,k+dm);if(r){m[i]=k+dm;let z=quant(baseEnergy()[0]);m[i]=k;C-=g*n*Math.sqrt(dm===1?k+1:k)*Math.exp(r.delta)*(z-f)}}}
if(!Number.isFinite(C))throw Error("C");return [E,leak,C]}
let start=Date.now();for(let i=0;i<burn*3*L;i++)move(i<80);
let out=[],tail=[],raw=[],control=[];let measureStart=Date.now();for(let j=0;j<samples;j++){for(let i=0;i<thin*3*L;i++)move(false);let [E,l,C]=energy();raw.push(E);control.push(C);out.push(E+coef*C);tail.push(l)}
let elapsed=Date.now()-start,measured=Date.now()-measureStart,mean=out.reduce((a,b)=>a+b,0)/samples,varp=out.reduce((z,x)=>z+(x-mean)**2,0)/(samples-1),leak=tail.reduce((a,b)=>a+b,0)/samples;
let blockSizes=[8,16,32,64],blocks={};for(let b of blockSizes){let z=[];for(let i=0;i+b<=samples;i+=b)z.push(out.slice(i,i+b).reduce((a,b)=>a+b,0)/b);let m=z.reduce((a,b)=>a+b,0)/z.length,v=z.reduce((a,x)=>a+(x-m)**2,0)/(z.length-1);blocks[b]={n:z.length,means:z,SE:Math.sqrt(v/z.length)}}
return {cv,coef,L,kind,t,seed,burn,samples,thin,mean,site:mean/L,varProjected:varp,rawVariance:raw.reduce((z,x)=>z+x*x,0)/samples-(raw.reduce((z,x)=>z+x,0)/samples)**2,physicalLeak:leak,leak,acceptance:accepts/tries,typeAcceptance:accepted.map((x,i)=>x/types[i]),tries,elapsed,measured,checkMax,blocks,values:out,raw,control,tail}
}