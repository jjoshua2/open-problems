
function screen() {
 const S=10n**50n,T=10n**12n,D0=2048n;
 const F=(a,b)=>{if(b<=0n)throw Error('den');return a>=0n?a/b:-((-a+b-1n)/b)},C=(a,b)=>-F(-a,b);
 const point=(a,b=1n)=>[F(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),scale=(a,n)=>n>=0n?[a[0]*n,a[1]*n]:[a[1]*n,a[0]*n],min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y),
 mul=(a,b)=>{let q=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[F(min(q),S),C(max(q),S)]},div=(a,b)=>{if(b[0]<=0n)throw Error('nonpositive interval divisor');let q=[F(a[0]*S,b[0]),F(a[0]*S,b[1]),F(a[1]*S,b[0]),F(a[1]*S,b[1])],r=[C(a[0]*S,b[0]),C(a[0]*S,b[1]),C(a[1]*S,b[0]),C(a[1]*S,b[1])];return[min(q),max(r)]},sq=a=>a[0]>=0n?[F(a[0]*a[0],S),C(a[1]*a[1],S)]:a[1]<=0n?[F(a[1]*a[1],S),C(a[0]*a[0],S)]:[0n,C(max([a[0]*a[0],a[1]*a[1]]),S)];
 const fact=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z};
 const root=n=>{let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m}if(a*a>n||b*b<=n)throw Error('sqrt');return a};
 // 100 terms at 1/5 and 45 at 1/239; positive alternating remainders, exact directed.
 const atan=(d,N)=>{let z=[0n,0n];for(let j=0;j<N;j++){let d1=BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1);z=add(z,point(j%2?-1n:1n,d1));}let rem=C(S,BigInt(2*N+1)*BigInt(d)**BigInt(2*N+1));return N%2?[z[0]-rem,z[1]]:[z[0],z[1]+rem]};
 const pi=sub(scale(atan(5,100),16n),scale(atan(239,45),4n)),sqrtpi=[root(pi[0]*S),root(pi[1]*S)+1n],gamma=div(point(4),sqrtpi);
 // Cartesian indices Xx,Xy,Yx,Yy. All oscillator quanta n=1,3 and X exchange odd.
 let basis=[];for(let n of [1,3])for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++)for(let c=0;c<=n-a-b;c++){let d=n-a-b-c;if((a+b)%2)basis.push({n,idx:[a,b,c,d],norm:(2n**BigInt(n)*fact(a)*fact(b)*fact(c)*fact(d)).toString(),H0:4*(n+3)});}
 if(basis.length!==12)throw Error('rank');
 const herm=[[1n],[0n,2n],[-2n,0n,4n],[0n,-12n,0n,8n]],prod=(a,b)=>{let p=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)p[i+j]+=a[i]*b[j];return p};
 let keys=[],dict=new Map(),polys=[];
 // Degree ≤6, parity across x/y axes; odd total integrated 0; total X even ensures even sqrt3 count.
 for(let i=0;i<12;i++)for(let j=0;j<=i;j++){let pp=basis[i].idx.map((a,k)=>prod(herm[a],herm[basis[j].idx[k]])),terms=[];
 for(let a=0;a<pp[0].length;a++)for(let b=0;b<pp[1].length;b++)for(let c=0;c<pp[2].length;c++)for(let d=0;d<pp[3].length;d++){let w=pp[0][a]*pp[1][b]*pp[2][c]*pp[3][d];if(!w||(a+c)%2||(b+d)%2)continue;if((a+b)%2||(a+b+c+d)>6)throw Error('parity');let key=[a,b,c,d].join(',');if(!dict.has(key)){dict.set(key,keys.length);keys.push([a,b,c,d])}terms.push([dict.get(key),w]);}polys.push({i,j,terms});}
 let nodes=[];for(let j=1;j<=64;j++)nodes.push([j,1]);for(let j=1;j<=24;j++)nodes.push([64+8*j,8]);if(nodes.length!==88)throw Error('nodes');
 // A=I+s² v vᵀ, scale2048; off is coeff of sqrt3. Fold ± off symmetry (X-total even).
 const gauss=[];
 for(let [j,h] of nodes){let k=j*j;gauss.push([4*k,0,0,h]);gauss.push([k,3*k,k,h]);gauss.push([k,3*k,-k,h]);}
 const aggregate=(products)=>{let m=new Map(),record=(a,b,c,w)=>{let key=[a,b,Math.abs(c)].join(',');m.set(key,(m.get(key)||0)+w)};if(!products)for(let [a,b,c,w] of gauss)record(a,b,c,w);else for(let x of gauss)for(let y of gauss)record(x[0]+y[0],x[1]+y[1],x[2]+y[2],x[3]*y[3]);return m};
 const maps=[aggregate(false),aggregate(true)];
 function moments(map,denWeight) {
  let out=keys.map(()=>[0n,0n]),n=0,weight=0;
  const lookupKeys=keys.map(([a,b,c,d])=>[a,c,b,d,(a+b+c+d)/2,((a%2)&&(b%2))?3n:1n]);
  for(let [key,w] of map){let [a,b,c]=key.split(',').map(BigInt);let xx=D0+a,yy=D0+b,xy=c,det=xx*yy-3n*xy*xy;if(det<=0n)throw Error('PD');let nx=yy*1024n,ny=xx*1024n,nxy=-xy*1024n,cache=new Map([['0,0',1n]]);
   function wk(a,b){let k=a+','+b;if(cache.has(k))return cache.get(k);if(a<0||b<0||(a+b)%2)return 0n;let res=0n;if(a===0)res=b===0?1n:BigInt(b-1)*ny*wk(0,b-2);else{if(a>=2)res+=BigInt(a-1)*nx*wk(a-2,b);if(b>=1)res+=BigInt(b)*nxy*wk(a-1,b-1)*((a-1)%2?3n:1n)}cache.set(k,res);return res;}
   let detpow=[det,det*det,det**3n,det**4n],f=S*D0*D0*BigInt(w);
   for(let k=0;k<lookupKeys.length;k++){let [a,c,b,d,q,sqrt3]=lookupKeys[k],v=wk(a,c)*wk(b,d)*sqrt3*f;let den=detpow[q]*BigInt(denWeight);out[k][0]+=F(v,den);out[k][1]+=C(v,den);}
   n++;weight+=w;
  }
  return {out,unique:n,weight};
 }
 let m1=moments(maps[0],32),m2=moments(maps[1],1024);
 if(m1.weight!==3*256||m2.weight!==(3*256)**2)throw Error('weight');
 function mat(m){let a=Array.from({length:12},()=>Array(12));for(let {i,j,terms}of polys){let z=[0n,0n];for(let [k,w]of terms)z=add(z,scale(m.out[k],w));a[i][j]=a[j][i]=z;}return a}
 const M=mat(m1),M2=mat(m2);
 // independently verify overlap at A=I via same machinery weighted identity.
 let ident=mat(moments(new Map([['0,0,0',1]]),1));for(let i=0;i<12;i++)for(let j=0;j<12;j++){let v=point(i===j?BigInt(basis[i].norm):0n);if(ident[i][j][0]!==v[0]||ident[i][j][1]!==v[1])throw Error('norm check')}
 const B=Array.from({length:12},()=>Array(12));for(let i=0;i<12;i++)for(let j=0;j<=i;j++){let z=M2[i][j];for(let k=0;k<12;k++)z=sub(z,div(mul(M[i][k],M[k][j]),point(BigInt(basis[k].norm))));B[i][j]=B[j][i]=mul(sq(gamma),z);}
 // Radial Coulomb lower Jensen: F(rho)>=3 sum h exp(-s^2 rho²). Tangent at rho²=10.
 function expneg(n,d){if(n===0n)return point(1);let k=0;while(n> d){d*=2n;k++;}let term=point(1),sum=term;for(let j=1;j<=100;j++){term=mul(term,point(n,d*BigInt(j)));sum=add(sum,term);}term=mul(term,point(n,d*101n));sum[1]+=2n*term[1];let z=div(point(1),sum);while(k--)z=sq(z);return z}
 let mu=[0n,0n],slope=[0n,0n];for(let [j,w]of nodes){let k=BigInt(j*j),e=expneg(10n*k,1024n),term=mul(e,point(3*w,32));mu=add(mu,term);slope=add(slope,mul(term,point(k,1024n)));}
 mu=mul(mu,gamma);slope=mul(slope,gamma);
 const reserve=point(1,8),condition=sub(reserve,slope),intercept=add(mu,scale(slope,10n)),poleRad=add(point(121,4),intercept),poleFree=point(32); // 4+(15/16)*28=30.25.
 if(condition[0]<0n)throw Error('negative tangent reserve slope');
 function ld(A){let n=A.length,L=Array.from({length:n},()=>Array(n).fill(null)),piv=[];for(let i=0;i<n;i++){let d=A[i][i];for(let k=0;k<i;k++)d=sub(d,mul(sq(L[i][k]),piv[k]));piv.push(d);if(d[0]<=0n)return {ok:false,index:i,piv};for(let j=i+1;j<n;j++){let z=A[j][i];for(let k=0;k<i;k++)z=sub(z,mul(mul(L[j][k],L[i][k]),piv[k]));L[j][i]=div(z,d);}}return {ok:true,piv}}
 function gate(pole,target){const Eg=point(target,10000000),Qgap=sub(pole,Eg);if(Qgap[0]<=0n)throw Error('pole'); // choose fixed lower endpoint pole conservatively as point.
 const dg=[Qgap[0],Qgap[0]],A=Array.from({length:12},()=>Array(12));for(let i=0;i<12;i++)for(let j=0;j<=i;j++){let z=sub(mul(gamma,M[i][j]),div(B[i][j],dg));if(i===j)z=add(z,mul(sub(point(basis[i].H0),Eg),point(BigInt(basis[i].norm))));A[i][j]=A[j][i]=z}return{target,pole,Qgap,A,ld:ld(A)}}
 const gates=[206781624,207281624].flatMap(t=>[gate(poleRad,t),gate(poleFree,t)]);
 return {scale:String(S),pi,gamma,basis,keys,polys:polys.map(({i,j,terms})=>({i,j,terms:terms.map(([k,w])=>[k,String(w)])})),m1,m2,M,M2,B,mu,slope,reserve,condition,intercept,poleRad,poleFree,gates};
}

if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(screen(),(_,x)=>typeof x==="bigint"?String(x):x));
