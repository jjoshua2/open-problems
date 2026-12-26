function setup(q){
let g=2.2360679775,w=5,U=1,M=6,P=7,L=4,np=P**4,N=16,pc=x=>{let a=0;while(x){x&=x-1;a++}return a},es=[],ix=new Map;
for(let a=0;a<N;a++)if(pc(a)===2)for(let b=0;b<N;b++)if(pc(b)===2){ix.set(a+16*b,es.length);es.push([a,b])}
let sinlog=Array.from({length:4},(_,x)=>x?Math.log(Math.sin(Math.PI*x/4)):0),F=[1,1,2,6,24,120,720],lf=F.map(Math.log),pow=[1,7,49,343],ph=Array.from({length:np},(_,m)=>pow.map(p=>Math.floor(m/p)%P)),ne=es.length,D=ne*np;
let n=es.map(([x,y])=>Array.from({length:4},(_,i)=>((x>>i)&1)+((y>>i)&1))),d=n.map(a=>a.filter(x=>x===2).length),J=n.map(a=>a.reduce((z,x,i)=>z+(x-1)*(a[(i+1)%4]-1),0)),sl=es.map(([a,b])=>[a,b].map(m=>{let z=[];for(let i=0;i<4;i++)if(m>>i&1)z.push(i);return sinlog[z[1]-z[0]]}).reduce((a,b)=>a+b));
let alpha=(x,c=1)=>c*(g*x/w+.05),logref=(e,m,c=1)=>sl[e]+n[e].reduce((z,x,i)=>{let a=alpha(x,c);return z-a*a/2+ph[m][i]*Math.log(a)},0),logfac=ph.map(a=>a.reduce((z,x)=>z+lf[x],0));
let qnorm=0,bnorm=0;for(let e=0;e<ne;e++)for(let m=0;m<np;m++){qnorm+=Math.exp(2*Math.log(q[e*np+m])-logfac[m]);bnorm+=Math.exp(2*logref(e,m)-logfac[m])}
let ratioNorm=.5*Math.log(bnorm/qnorm),localRatio=new Float64Array(D),base=new Float64Array(D),feat=new Float64Array(D),diag=new Float64Array(D),leak=new Float64Array(D);
for(let e=0;e<ne;e++)for(let m=0;m<np;m++){let i=e*np+m;localRatio[i]=Math.log(q[i])-logref(e,m)+ratioNorm;base[i]=logref(e,m);diag[i]=U*d[e]+w*ph[m].reduce((z,x)=>z+x,0);leak[i]=ph[m].reduce((z,x,j)=>z+(x===M?g*g*n[e][j]**2*(M+1):0),0)}
function rotateMask(x,s){return ((x>>s)|(x<<(4-s)))&15}
for(let e=0;e<ne;e++)for(let m=0;m<np;m++){let v=0;for(let s=0;s<4;s++){let [a,b]=es[e],re=ix.get(rotateMask(a,s)+16*rotateMask(b,s)),r=0;for(let i=0;i<4;i++)r+=ph[m][(i+s)%4]*pow[i];v+=localRatio[re*np+r]}feat[e*np+m]=v/4}
let hops=es.map(([a,b])=>{let h=[];for(let p=0;p<2;p++)for(let i=0;i<4;i++){let j=(i+1)%4,x=p?b:a;if(((x>>i)^(x>>j))&1){let y=x^(1<<i)^(1<<j);h.push(ix.get(p?a+16*y:y+16*b))}}return h});
return {g,w,U,M,P,L,np,es,ix,n,d,J,sl,ph,pow,F,lf,logfac,base,feat,localRatio,ratioNorm,diag,leak,hops,logref,D}
}
function evalCase(s,kind,t,returnQ=false){
let {g,w,M,np,es,n,d,J,ph,pow,logfac,base,feat,diag,leak,hops,logref,D}=s,q=new Float64Array(D),amp=new Float64Array(D),mx=-Infinity;
for(let e=0;e<es.length;e++)for(let m=0;m<np;m++){let i=e*np+m,v=kind==="coherent"?logref(e,m,t):base[i]+t*(kind==="q"?feat[i]:kind==="D"?d[e]:kind==="J"?J[e]:0);q[i]=v;mx=Math.max(mx,v-logfac[m]/2)}
for(let i=0;i<D;i++)amp[i]=Math.exp(q[i]-logfac[i%np]/2-mx);
let N=0,E=0,E2=0,Lk=0;
for(let e=0;e<es.length;e++)for(let m=0;m<np;m++){let i=e*np+m,a=amp[i],h=diag[i]*a;for(let j of hops[e])h-=amp[j*np+m];for(let x=0;x<4;x++){let k=ph[m][x],c=g*n[e][x];if(k<M)h-=c*Math.sqrt(k+1)*amp[i+pow[x]];if(k>0)h-=c*Math.sqrt(k)*amp[i-pow[x]]}N+=a*a;E+=a*h;E2+=h*h;Lk+=a*a*leak[i]}
let out={kind,t,E:E/N/4,varProjected:E2/N-(E/N)**2,varFull:(E2+Lk)/N-(E/N)**2,tailLeak:Lk/N};if(returnQ){let qmax=q.reduce((a,b)=>Math.max(a,b),-Infinity);out.Q=Array.from(q,v=>Math.round(Math.exp(v-qmax)*1e12));}return out}
