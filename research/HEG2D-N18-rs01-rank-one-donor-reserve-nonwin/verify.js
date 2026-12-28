function exact(){
const F=10n**30n,D=10n**45n,T=10n**12n,R=24,fd=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cd=(a,b)=>-fd(-a,b),lo=(a,b)=>fd(a*F,b),hi=(a,b)=>cd(a*F,b),rt=n=>{let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m*m<=n)l=m;else h=m;}return l;};
let pl=0n,pu=0n;for(let x of [2n,3n]){for(let j=0n;j<=100n;j++){let den=(2n*j+1n)*x**(2n*j+1n);if(j%2n===0n){pl+=D/den;pu+=cd(D,den);}else{pl-=cd(D,den);pu-=D/den;}}pl-=cd(D,203n*x**203n);}pl*=4n;pu*=4n;
let kL=fd(100n*pl*F,9n*D),kU=cd(100n*pu*F,9n*D),vL=fd(50n*D*F,9n*pu),vU=cd(50n*D*F,9n*pl),hL=fd(724743379338617184419216688510038939400n,10n**6n),hU=cd(724743379362553721243594273078069419424n,10n**6n);
let holes=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)holes.push([x,y]);const out=(x,y)=>Math.abs(x)>1||Math.abs(y)>1;let groups=new Map,nop=0,nsame=0;
function pair(A,B,opp){let [ax,ay]=A,[bx,by]=B;for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++){let tx=ax+bx-x,ty=ay+by-y;if(!out(x,y)||!out(tx,ty)||Math.abs(tx)>R||Math.abs(ty)>R)continue;if(!opp&&(x>tx||(x===tx&&y>=ty)))continue;let d=(x-ax)**2+(y-ay)**2,e=(x-bx)**2+(y-by)**2,K=24+x*x+y*y+tx*tx+ty*ty-ax*ax-ay*ay-bx*bx-by*by;if(K<28||K%2||d===0||e===0)throw Error('census');let key=[K,opp?d:Math.min(d,e),opp?0:Math.max(d,e)].join(',');groups.set(key,(groups.get(key)||0)+(opp?1:2));if(opp)nop++;else nsame+=2;}}
for(let A of holes)for(let B of holes)pair(A,B,true);for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)pair(holes[i],holes[j],false);
let hist=[...groups].map(([k,n])=>[...k.split(',').map(Number),n]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);let amps=hist.map(([K,d,e,n])=>{let x=BigInt(d),y=BigInt(e),l,u;if(!e){l=lo(1n,x);u=hi(1n,x);}else if(d===e){l=u=0n;}else{let s=rt(x*y*F*F),su=s+(s*s===x*y*F*F?0n:1n);l=lo(1n,x)+lo(1n,y)-cd(2n*F*F,s);u=hi(1n,x)+hi(1n,y)-fd(2n*F*F,su);if(l<0n)l=0n;}return [K,n,fd(vL*l,F),cd(vU*u,F)];});
let rows=[];
for(let [Eint,s,L]of [[721790000000000n,5n,2582766000000n],[721790000000000n,20n,-6618204000000n],[721890000000000n,5n,2582766000000n],[721890000000000n,20n,-6618204000000n]]){let E=Eint*F/T,aL=fd(kL*(s-1n),s),aU=cd(kU*(s-1n),s),b=s*L*F/T,zL=hL-aU*24n-b,zU=hU-aL*24n-b,Alo=0n,Ahi=0n;
for(let [K,n,l,u]of amps){let dL=aL*BigInt(K)+b-E,dU=aU*BigInt(K)+b-E;if(dL<=0n)throw Error('D');Alo+=fd(l*F*BigInt(n),dU);Ahi+=cd(u*F*BigInt(n),dL);}
let c=fd(aL*(2n*BigInt(R)-6n),BigInt(R))+fd(aL*24n+b-E,BigInt(R)**2n);if(c<=0n)throw Error('tail');let tailop=cd(81n*vU*F*4n,c*BigInt(R-1)**2n),tailsame=cd(36n*vU*F*9n*BigInt(R)**2n*2n,c*BigInt(R-3)**2n*BigInt(R-1)**4n),A=Ahi+tailop+tailsame;
let margin=hL-E-cd(zU*A,zU+A),opt=hU-E-fd(zL*Alo,zL+Alo),plain=hL-E-A;
rows.push(Object.fromEntries(Object.entries({E:Eint,s,L,aL,aU,b,zL,zU,Alo,Ahi,c,tailop,tailsame,A,margin,opt,plain}).map(([k,v])=>[k,String(v)])));}
return {F:String(F),pi:[String(pl),String(pu)],k:[String(kL),String(kU)],v2:[String(vL),String(vU)],h:[String(hL),String(hU)],nop,nsame,groups:hist.length,hist,rows};
}
console.log(JSON.stringify(exact(),null,2));