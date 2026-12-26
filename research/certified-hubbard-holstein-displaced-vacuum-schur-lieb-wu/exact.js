const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g];}
const P=s=>{let z=String(s);if(z.includes('/'))return q(...z.split('/'));let[a,b='']=z.split('.');return q(a+b,10n**BigInt(b.length));},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),abs=a=>a[0]<0n?N(a):a,min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,q(0));
function ck(c,m){if(!c)throw Error(m);}
const comb=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;},fac=[1n];for(let j=1;j<=64;j++)fac.push(fac[j-1]*BigInt(j));
function atan(d,n){let t=sum(Array.from({length:n},(_,j)=>q(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1))));let s=A(t,q(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return[min(t,s),max(t,s)];}
const a=atan(5,32),b=atan(239,16),pi=[S(M(q(16),a[0]),M(q(4),b[1])),S(M(q(16),a[1]),M(q(4),b[0]))];
function sqrtI(x){let scale=10n**35n,lo=0n,hi=scale;while(hi*hi*x[1]<=x[0]*scale*scale)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m*x[1]<=x[0]*scale*scale)lo=m;else hi=m;}return[q(lo,scale),q(hi,scale)];}
const ci=[D(q(1),sqrtI(pi[1])[1]),D(q(1),sqrtI(pi[0])[0])];
function low(x,scale=10n**18n){let n=x[0]*scale/x[1];if(x[0]<0n&&x[0]*scale%x[1])n--;return q(n,scale);}
function hor(H,y){return H.slice().reverse().reduce((r,c)=>A(M(r,y),c),q(0));}


function positivity(A0){let n=A0.length,den=1n;for(let row of A0)for(let x of row)den=den/gcd(den,x[1])*x[1];let m=A0.map(r=>r.map(x=>x[0]*(den/x[1]))),p=1n,min=1e9,last=0n;for(let k=0;k<n;k++){let z=m[k][k];if(z<=0n)throw Error('nonpositive '+k);min=Math.min(min,z.toString().length);for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){let a=m[i][j]*z-m[i][k]*m[k][j];if(a%p)throw Error('bareiss');m[i][j]=m[j][i]=a/p}p=z;last=z}return{n,min,last:String(last),den:String(den)}}
function expI(x){let scale=10n**24n,s=0;while(cmp(x,q(1,2))>0n){x=D(x,q(2));s++}let v=q(1),term=q(1),lower=q(0);for(let k=1;k<=28;k++){term=D(M(term,N(x)),q(k));v=A(v,term);if(k%2)lower=v}let l=lower[0]*scale/lower[1],h=(v[0]*scale+v[1]-1n)/v[1];for(let k=0;k<s;k++){l=l*l/scale;h=(h*h+scale-1n)/scale}return[q(l,scale),q(h,scale)]}
const IA=(x,y)=>[A(x[0],y[0]),A(x[1],y[1])],IN=x=>[N(x[1]),N(x[0])],IS=(x,y)=>IA(x,IN(y)),IM=(x,y)=>{let z=x.flatMap(a=>y.map(b=>M(a,b)));return[z.reduce(min),z.reduce(max)]},I=x=>[x,x];
function block(n,u,d,t,ue,g,w,alpha,ell,eb){
const pop=x=>x.toString(2).split("1").length-1,ss=Array.from({length:1<<n},(_,i)=>i),aa=ss.filter(x=>pop(x)===u),bb=ss.filter(x=>pop(x)===d),st=aa.flatMap(x=>bb.map(y=>[x,y])),dim=st.length,idx=new Map(st.map((x,i)=>[x.join(","),i])),zero=()=>Array.from({length:dim},()=>Array.from({length:dim},()=>q(0))),K=zero(),J=zero();
for(let [i,[x,y]]of st.entries()){J[i][i]=M(ue,q(4*pop(x&y)-2*(u+d)+n,4));for(let spin=0;spin<2;spin++)for(let p=0;p<n-1;p++){let z=spin?y:x;if(((z>>p)^(z>>(p+1)))&1){let r=z^(1<<p)^(1<<(p+1));K[idx.get((spin?[x,r]:[r,y]).join(","))][i]=N(t)}}}
let bare=K.map((r,i)=>r.map((x,j)=>S(A(x,J[i][j]),i===j?eb:q(0)))),bareCert=positivity(bare),gap=S(A(w,M(alpha,eb)),ell);if(gap[0]<=0n)throw Error('gap');let cache=new Map;function W(i,j){let z=0;for(let k=0;k<n;k++)z+=(((st[i][0]>>k)&1)+((st[i][1]>>k)&1)-((st[j][0]>>k)&1)-((st[j][1]>>k)&1))**2;if(!cache.has(z))cache.set(z,expI(D(M(q(z),pow(g,2)),M(q(2),pow(w,2)))));return cache.get(z)}
let PKP=K.map((r,i)=>r.map((x,j)=>IM(I(x),W(i,j)))),K2=K.map(r=>r.map((_,j)=>r.reduce((s,x,k)=>A(s,M(x,K[k][j])),q(0)))),P2=PKP.map(r=>r.map((_,j)=>r.reduce((s,x,k)=>IA(s,IM(x,PKP[k][j])),I(q(0))))),C=K2.map((r,i)=>r.map((x,j)=>IS(IM(I(x),W(i,j)),P2[i][j]))),Smat=PKP.map((r,i)=>r.map((x,j)=>IS(IS(IM(I(alpha),IA(x,I(J[i][j]))),I(i===j?ell:q(0))),IM(I(D(pow(alpha,2),gap)),C[i][j]))));
let mid=Smat.map(r=>r.map(x=>D(A(x[0],x[1]),q(2)))),rad=Smat.map(r=>r.map(x=>D(S(x[1],x[0]),q(2))));for(let i=0;i<dim;i++){for(let j=0;j<dim;j++)if(cmp(mid[i][j],mid[j][i])||cmp(rad[i][j],rad[j][i]))throw Error('sym');mid[i][i]=S(mid[i][i],sum(rad[i]))}let cert=positivity(mid);return{n,u,d,dim,eb:str(eb),ell:str(ell),gap:str(gap),bareCert,cert}
}
