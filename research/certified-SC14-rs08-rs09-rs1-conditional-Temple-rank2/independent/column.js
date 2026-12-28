function col(R){
const S=10n**24n,up=(a,b)=>(a+b-1n)/b,ks=[[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]],sq=(a,b,c)=>a*a+b*b+c*c;
let tab=new Map,inv=[],univ=0n,op=0n,same=0n,nop=0,ns=0;for(let n=1;n<=3*R*R+12*R+12;n++)inv[n]=up(S,BigInt(n)**2n);
for(let a=-R;a<=R;a++)for(let b=-R;b<=R;b++)for(let c=-R;c<=R;c++){let d=sq(a,b,c);if(d)univ+=inv[d]}
for(let i=0;i<7;i++)for(let j=0;j<7;j++){let p=ks[i],q=ks[j];for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let d=sq(x,y,z);if(!d)continue;let a=[p[0]-x,p[1]-y,p[2]-z],b=[q[0]+x,q[1]+y,q[2]+z];if(sq(...a)<=1||sq(...b)<=1)continue;op+=inv[d];nop++;
if(i<j&&a.some((v,k)=>v!==b[k])){let e=sq(b[0]-p[0],b[1]-p[1],b[2]-p[2]),key=d*100000+e,v=tab.get(key);if(v===undefined){v=up(S*BigInt(d-e)**2n,BigInt(d*e)**2n);tab.set(key,v)}same+=v;ns++}
}}
let r=BigInt(R),M=r+1n,tU=up(S*(72n*r*r+2n),3n*r**3n),tS=up(S*21n*16n*(M+1n)**2n*M*M*(40n*r*r+2n),5n*(M-2n)**4n*r**5n),v2=up((40965153197n*10n**12n)**2n,S),Bop=up((op+49n*tU)*v2,S),Bsame=up((same+tS)*v2,S),Bgeneric=up(91n*(univ+tU)*v2,S);return JSON.parse(JSON.stringify({R,nop,nsame:2*ns,check:ns,op,same,univ,tailUniversal:tU,tailSame:tS,Bop,Bsame,B:Bop+Bsame,Bgeneric},(k,v)=>typeof v==='bigint'?String(v):v))}
