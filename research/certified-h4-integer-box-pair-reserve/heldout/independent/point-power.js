function pointsAudit(){
 const B=10n**40n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),I=(n,d=1n)=>[fl(BigInt(n)*B,BigInt(d)),ce(BigInt(n)*B,BigInt(d))],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b)),prod=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y));return [fl(z.reduce((a,b)=>a<b?a:b),B),ce(z.reduce((a,b)=>a>b?a:b),B)]},quot=(a,b)=>{if(b[0]<=0n)throw Error('denominator');let z=a.flatMap(x=>b.map(y=>fl(x*B,y))),w=a.flatMap(x=>b.map(y=>ce(x*B,y)));return [z.reduce((a,b)=>a<b?a:b),w.reduce((a,b)=>a>b?a:b)]},sum=a=>a.reduce(plus,I(0)),root=n=>{let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m*m<=n)l=m;else h=m}return l},sr=a=>{if(a[0]<0n)throw Error('sqrt negative');let l=root(a[0]*B),u=root(a[1]*B);return[l,u+(u*u<a[1]*B?1n:0n)]},sq=a=>{let m=a[0]*a[0],n=a[1]*a[1];return [a[0]<=0n&&a[1]>=0n?0n:fl(m<n?m:n,B),ce(m>n?m:n,B)]};
 const W=[50000,-13500,-496080,1345012,-1370744,-600108,3012880,-2796500,755448,227144,-113552],D=[-199500,1984320,-6325060,7924464,4200756,-24063040,25168500,-7554480,-2498584,1362624],h=[5,-12,0,20,-15,0,2];
 function poly(c,den,t){let p=I(c.at(-1),den);for(let j=c.length-2;j>=0;j--)p=plus(prod(p,t),I(c[j],den));return p}
 const dist=(a,b)=>sr(sum(a.map((x,i)=>sq(sub(x,b[i])))));
 function residual(d){if(d[0]>=4n*B)return I(0);if(d[0]<=0n||d[1]>4n*B)throw Error('boundary');return quot(poly(h,5,quot(d,I(4))),d)}
 const make=(x,y,z)=>[I(x,1000),I(y,1000),I(z,1000)];
 function C(nuc){let c=I(-3*nuc.length,5);for(let i=0;i<nuc.length;i++)for(let j=0;j<i;j++)c=plus(c,residual(dist(nuc[i],nuc[j])));return c}
 function Eval(nuc,pts){let cn=C(nuc),Qs=[],P=I(0);for(let i=0;i<pts.length;i++){
  let V=[I(0),I(0),I(0)],ds=I(0);
  for(let a of nuc){let r=dist(pts[i],a);if(r[0]>=4n*B)continue;if(r[0]<=0n||r[1]>4n*B)throw Error('point domain');let t=quot(r,I(4)),w=poly(W,50000,t),z=poly(D,400000,t);ds=plus(ds,z);V=V.map((v,k)=>plus(v,quot(prod(w,sub(pts[i][k],a[k])),r)))}
  Qs.push(plus(ds,prod(I(1,2),sum(V.map(sq)))));
  for(let j=0;j<i;j++)P=plus(P,residual(dist(pts[i],pts[j])));
 }
 let result=plus(sub(cn,sum(Qs)),P);return {constant:cn.map(String),Qs:Qs.map(a=>a.map(String)),pair:P.map(String),upper:result.map(String),upper12:String(ce(result[1]*10n**12n,B)),constantFloor:String(fl(cn[0]*1000000n,B))};
 }
 const rectangle=(x,y,z)=>[-1,1].flatMap(i=>[-1,1].map(j=>make(i*x,j*y,z)));
 return {positive:[1800,3000].map(x=>{let a=C(rectangle(x/2,1200,0));return {x,constant:a.map(String),floor:String(fl(a[0]*1000000n,B))}}),negative:[Eval(rectangle(2000,2000,0),rectangle(1350,1950,50)),Eval([make(-700,0,0),make(700,0,0)],[make(950,50,50),make(-950,50,50)])]};
}