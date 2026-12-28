function rs2(R){
const S=10n**24n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),vL=40965153196n*10n**12n,vU=40965153197n*10n**12n,kL=326932919761n*10n**12n,kU=326932919762n*10n**12n,selfL=-2556038366014n*10n**12n,selfU=-2556038366011n*10n**12n;
let hLo=12n*kL+selfL-ce(51n*vU,2n),hHi=12n*kU+selfU-fl(51n*vL,2n); // 12+24/2+6/4=25.5
let ks=[[0,0,0]];for(let j=0;j<3;j++)for(let d of [-1,1]){let a=[0,0,0];a[j]=d;ks.push(a)}
const norm=a=>a.reduce((s,x)=>s+x*x,0),dist=(a,b)=>norm(a.map((x,j)=>x-b[j])),v2=ce(vU*vU,S);
let op=0n,same=0n,nop=0,nsame=0,univ=0n,check=0,map=new Map;for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){let q=[x,y,z],d=norm(q);if(!d)continue;let V=ce(S,BigInt(d)**2n);univ+=V;
for(let i=0;i<7;i++)for(let j=0;j<7;j++){let a=ks[i],b=ks[j],p=a.map((t,k)=>t+q[k]),r=b.map((t,k)=>t-q[k]);if(norm(p)<=1||norm(r)<=1)continue;op+=V;nop++;if(i<j&&dist(p,r)>0){let d2=dist(r,a);if(!d2)throw Error("transfer");let key=d+":"+d2,t=map.get(key);if(t===undefined){t=ce(S*BigInt(d-d2)**2n,BigInt(d*d2)**2n);map.set(key,t)}same+=t;nsame+=2;check++}}
// same accumulator uses i<j spatial unordered, each species x2 and output factor1/2 cancel.
}
let r=BigInt(R),M=r+1n,tailUniversal=ce(S*(72n*r*r+2n),3n*r**3n),tailSame=ce(S*21n*16n*(M+1n)**2n*M*M*(40n*r*r+2n),5n*(M-2n)**4n*r**5n);
let Bop=ce((op+49n*tailUniversal)*v2,S),Bsame=ce((same+tailSame)*v2,S),Bgeneric=ce(91n*(univ+tailUniversal)*v2,S);
return Object.fromEntries(Object.entries({R,hLo,hHi,nop,nsame,check,op,same,univ,tailUniversal,tailSame,Bop,Bsame,B:Bop+Bsame,Bgeneric}).map(([k,v])=>[k,String(v)]))
}
return rs2;