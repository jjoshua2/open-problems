function audit(R){
const S=10n**36n,old=10n**24n,vl=1329807601338108926466375n*10n**12n,vu=1329807601338108926466593n*10n**12n;
function fl(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}function ce(a,b){return -fl(-a,b)}
function root(n){let l=0n,h=1n<<BigInt((n.toString(2).length+1)>>1);h++;while(h-l>1n){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m}return l}
const sq=(a)=>a[0]*a[0]+a[1]*a[1],dist=(a,b)=>sq([a[0]-b[0],a[1]-b[1]]),shell=[];for(let y=-2;y<=2;y++)for(let x=-2;x<=2;x++)if(x*x+y*y<=2)shell.push([x,y]);
let pairs=new Map,hist={},dSum=0,K=0,hL=0n,hU=0n,cache=new Map;
function c(d){if(d<=0)throw Error('transfer');if(!cache.has(d)){let z=root(S*S/BigInt(d));if(z*z*BigInt(d)>S*S||(z+1n)**2n*BigInt(d)<=S*S)throw Error('sqrt');cache.set(d,[fl(vl*z,S),ce(vu*(z+1n),S)])}return cache.get(d)}
for(let i=0;i<9;i++){K+=2*sq(shell[i]);for(let j=0;j<9;j++){let a=shell[i],b=shell[j],key=(a[0]+b[0])+','+(a[1]+b[1]);if(!pairs.has(key))pairs.set(key,[]);pairs.get(key).push([i,j]);if(j<i){let d=dist(a,b),[l,u]=c(d);hist[d]=(hist[d]||0)+2;dSum+=2*d;hL-=2n*u;hU-=2n*l}}}
hL+=BigInt(K)*34906585039886591538468266n*10n**12n-46679417452603610157371591n*10n**12n;hU+=BigInt(K)*34906585039886591538479645n*10n**12n-46679417428667073333277977n*10n**12n;
let Bop=0n,Bsame=0n,Cop=0n,Csame=0n,nop=0,nsame=0,minK=1e6;
for(let [key,pair] of pairs){let [sx,sy]=key.split(',').map(Number);for(let y=-R;y<=R;y++)for(let x=-R;x<=R;x++){let p=[x,y],r=[sx-x,sy-y];if(Math.max(...r.map(Math.abs))>R||sq(p)<=2||sq(r)<=2)continue;for(let [i,j] of pair){let a=shell[i],b=shell[j],v=c(dist(p,a)),dk=sq(p)+sq(r)-sq(a)-sq(b);if(dk<=0)throw Error('kinetic');minK=Math.min(minK,dk);nop++;Bop+=ce(v[1]*v[1],S);Cop+=ce(v[1]*v[1],S*BigInt(dk));if(i>j&&(y<r[1]||y===r[1]&&x<r[0])){let w=c(dist(r,a)),lo=v[0]-w[1],hi=v[1]-w[0];Bsame+=2n*ce(lo*lo>hi*hi?lo*lo:hi*hi,S);Csame+=2n*ce(lo*lo>hi*hi?lo*lo:hi*hi,S*BigInt(dk));nsame+=2}}}}
let M=BigInt(R),cn=2n*M-6n,V2=ce(vu*vu,S),op=ce(81n*V2*4n*M,cn*(M-1n)**2n),same=ce(V2*BigInt(dSum)*M**3n,cn*(M-3n)**2n*(M-1n)**4n),generic=ce(153n*V2*4n*M,cn*(M-1n)**2n);
let L=72169n*S/100n,U=722474310045542n*10n**24n,a=27925268031908n*10n**24n,b=1291383n*S/100000n,Q=28n*a+b,p=fl((Q-L)*S,Q+hU-2n*L),spec=fl((Q-hU)*S,Q-L),ratio=fl(p*S,spec+1n),ex=ce((U-b)*S,a)-BigInt(K)*S,delta=hL-U,signal=root(fl(delta*delta*p,S)),joint=root(fl(delta*delta*(Q-U),Q-U+delta)),out={};
for(let [name,t] of [['signed',op+same],['generic',generic]]){let x=ce(t*ex,S)*S,amp=root(x)+1n;let vals=[signal,joint].map(z=>z>amp?fl((z-amp)**2n,Bop+Bsame):0n);out[name]={amp,vals,opSU2:vals[1]/3n}}
let directAmp=root(ce((op+same+Csame)*ex,S)*S)+1n;out.direct={amp:directAmp,P:joint>directAmp?fl((joint-directAmp)**2n,Bop):0n};let gain=p-spec-1n;return JSON.parse(JSON.stringify({R,K,hL,hU,hist,dSum,nop,nsame,minK,Bop,Bsame,Cop,Csame,op,same,generic,p,spec,gain,Q,ratio,ex,signal,joint,out},(k,v)=>typeof v==='bigint'?String(v):v))
}return audit;