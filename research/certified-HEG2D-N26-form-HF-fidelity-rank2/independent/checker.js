function audit(R){
const S=10n**36n,old=10n**24n,vl=1106466806106075423424421n*10n**12n,vu=1106466806106075423424602n*10n**12n;
function fl(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}function ce(a,b){return -fl(-a,b)}
function root(n){let l=0n,h=1n<<BigInt((n.toString(2).length+1)>>1);h++;while(h-l>1n){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m}return l}
const sq=(a)=>a[0]*a[0]+a[1]*a[1],dist=(a,b)=>sq([a[0]-b[0],a[1]-b[1]]),shell=[];for(let y=-2;y<=2;y++)for(let x=-2;x<=2;x++)if(x*x+y*y<=4)shell.push([x,y]);
let pairs=new Map,hist={},dSum=0,K=0,hL=0n,hU=0n,cache=new Map;
function c(d){if(d<=0)throw Error('transfer');if(!cache.has(d)){let z=root(S*S/BigInt(d));if(z*z*BigInt(d)>S*S||(z+1n)**2n*BigInt(d)<=S*S)throw Error('sqrt');cache.set(d,[fl(vl*z,S),ce(vu*(z+1n),S)])}return cache.get(d)}
for(let i=0;i<13;i++){K+=2*sq(shell[i]);for(let j=0;j<13;j++){let a=shell[i],b=shell[j],key=(a[0]+b[0])+','+(a[1]+b[1]);if(!pairs.has(key))pairs.set(key,[]);pairs.get(key).push([i,j]);if(j<i){let d=dist(a,b),[l,u]=c(d);hist[d]=(hist[d]||0)+2;dSum+=2*d;hL-=2n*u;hU-=2n*l}}}
hL+=BigInt(K)*24166097335306101834324184n*10n**12n-56101677711383649526521560n*10n**12n;hU+=BigInt(K)*24166097335306101834332062n*10n**12n-56101677682615512567754420n*10n**12n;
let Bop=0n,Bsame=0n,nop=0,nsame=0,minK=1e6;
for(let [key,pair] of pairs){let [sx,sy]=key.split(',').map(Number);for(let y=-R;y<=R;y++)for(let x=-R;x<=R;x++){let p=[x,y],r=[sx-x,sy-y];if(Math.max(...r.map(Math.abs))>R||sq(p)<=4||sq(r)<=4)continue;for(let [i,j] of pair){let a=shell[i],b=shell[j],v=c(dist(p,a)),dk=sq(p)+sq(r)-sq(a)-sq(b);if(dk<=0)throw Error('kinetic');minK=Math.min(minK,dk);nop++;Bop+=ce(v[1]*v[1],S);if(i>j&&(y<r[1]||y===r[1]&&x<r[0])){let w=c(dist(r,a)),lo=v[0]-w[1],hi=v[1]-w[0];Bsame+=2n*ce(lo*lo>hi*hi?lo*lo:hi*hi,S);nsame+=2}}}}
let M=BigInt(R-1),cn=2n*M-8n,V2=ce(vu*vu,S),op=ce(169n*V2*4n*M,cn*(M-1n)**2n),same=ce(V2*BigInt(dSum)*M**3n,cn*(M-4n)**2n*(M-1n)**4n),generic=ce(325n*V2*4n*M,cn*(M-1n)**2n);
let L=116627n*S/100n,U=1191349434813977n*10n**24n,Q=1199349434813977n*10n**24n,a=19332877868244n*10n**24n,b=433888n*S/10000n,p=fl((Q-L)*S,Q+hU-2n*L),spec=fl((Q-hU)*S,Q-L),ratio=fl(p*S,spec+1n),ex=ce((U-b)*S,a)-BigInt(K)*S,delta=hL-U,signal=root(fl(delta*delta*p,S)),joint=root(fl(delta*delta*(Q-U),Q-U+delta)),out={};
for(let [name,t] of [['signed',op+same],['generic',generic]]){let x=ce(t*ex,S)*S,amp=root(x)+1n;let vals=[signal,joint].map(z=>z>amp?fl((z-amp)**2n,Bop+Bsame):0n);out[name]={amp,vals}}
return JSON.parse(JSON.stringify({R,K,hL,hU,hist,dSum,nop,nsame,minK,Bop,Bsame,op,same,generic,p,spec,ratio,ex,signal,joint,out},(k,v)=>typeof v==='bigint'?String(v):v))
}return audit;