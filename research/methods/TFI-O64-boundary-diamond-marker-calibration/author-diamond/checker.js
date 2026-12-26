function diamond(L,params,exact=false){
const N=L*L,S=1<<L,K=S*S,z=exact?0n:0,o=exact?1n:1,I=exact?BigInt:Number,A=exact?Array:Float64Array;
const w=params.map(([p,q])=>exact?[BigInt(p*p),BigInt(q*q),BigInt(p*q)]:[1,(q/p)*(q/p),q/p]);
const deg=(r,c)=>4-(r===0)-(c===0)-(r===L-1)-(c===L-1);let edges=[];
for(let r=0;r<L;r++)for(let c=0;c<L;c++)for(let [dr,dc,t] of [[0,1,0],[1,0,0],[1,1,1],[1,-1,1],[0,2,2],[2,0,2]]){let a=r+dr,b=c+dc;if(a>=L||b<0||b>=L)continue;edges.push([r,c,a,b,t===0?Math.min(2,8-deg(r,c)-deg(a,b)):t+2]);}
const PC=Array.from({length:S},(_,x)=>{let k=0;while(x){k+=x&1;x>>=1}return k}),hor=Array.from({length:S},(_,x)=>L-1-PC[(x^(x>>1))&(S/2-1)]);
function part(hole){
let norm=hole<0,d=norm?6:4,R=Array.from({length:L},()=>[]),C=Array.from({length:L},()=>[]),Far=Array.from({length:L},()=>[]),hf=o;
for(let [r,c,a,b,g]of edges){if(r*L+c===hole||a*L+b===hole){hf*=w[g][2];continue}if(a===r)R[r].push([c,b,g]);else if(a===r+1)C[a].push([c,b,g]);else Far[a].push([c,g]);}
function row(r,x){let v=o;for(let[c,b,g]of R[r])v*=w[g][((x>>c)^(x>>b))&1];return v}
function near(r,x,y){let v=o;for(let[c,b,g]of C[r])v*=w[g][((x>>c)^(y>>b))&1];return v}
let F=Array.from({length:d},()=>new A(K).fill(z)),rw=Array.from({length:L},(_,r)=>Array.from({length:S},(_,x)=>row(r,x)));
for(let x=0;x<S;x++)for(let y=0;y<S;y++){let j=x*S+y;F[0][j]=rw[0][x]*rw[1][y]*near(1,x,y);if(norm)F[3][j]=F[0][j]*I(hor[x]+hor[y]+L-PC[x^y]);}
for(let r=2;r<L;r++){let NF=Array.from({length:d},()=>new A(K)),v=Array.from({length:d},()=>new A(S));let far=Array.from({length:L},(_,i)=>{let e=Far[r].find(x=>x[0]===i);return e?w[e[1]]:[o,o]});
for(let y=0;y<S;y++){for(let k=0;k<d;k++)for(let x=0;x<S;x++)v[k][x]=F[k][x*S+y];
for(let j=0;j<L;j++){let bit=1<<j,[p,q]=far[j];let s=j>0&&j<L-1?1-2*(((y>>(j-1))^(y>>(j+1)))&1):0;let f=hole===((r-2)*L+j)||hole===r*L+j||hole===(r-1)*L+j-1||hole===(r-1)*L+j+1?-1:1;let a=I(s),b=I(s*f),aa=I(s*s),ab=I(s*s*f),two=I(2);
for(let x=0;x<S;x++)if(!(x&bit)){let t=x+bit;
if(norm){for(let k of [0,3]){let x0=v[k][x],y0=v[k][t],x1=v[k+1][x],y1=v[k+1][t],x2=v[k+2][x],y2=v[k+2][t];
v[k][x]=p*x0+q*y0;v[k][t]=q*x0+p*y0;v[k+1][x]=p*(x1+a*x0)+q*(y1-a*y0);v[k+1][t]=q*(x1-a*x0)+p*(y1+a*y0);
v[k+2][x]=p*(x2+two*a*x1+aa*x0)+q*(y2-two*a*y1+aa*y0);v[k+2][t]=q*(x2-two*a*x1+aa*x0)+p*(y2+two*a*y1+aa*y0);}}
else {let x0=v[0][x],y0=v[0][t],x1=v[1][x],y1=v[1][t],x2=v[2][x],y2=v[2][t],x3=v[3][x],y3=v[3][t];v[0][x]=p*x0+q*y0;v[0][t]=q*x0+p*y0;v[1][x]=p*(x1+a*x0)+q*(y1-a*y0);v[1][t]=q*(x1-a*x0)+p*(y1+a*y0);v[2][x]=p*(x2+b*x0)+q*(y2-b*y0);v[2][t]=q*(x2-b*x0)+p*(y2+b*y0);v[3][x]=p*(x3+a*x2+b*x1+ab*x0)+q*(y3-a*y2-b*y1+ab*y0);v[3][t]=q*(x3-a*x2-b*x1+ab*x0)+p*(y3+a*y2+b*y1+ab*y0);}
}}
for(let u=0;u<S;u++){let i=y*S+u,ww=rw[r][u]*near(r,y,u),m=I(hor[u]+L-PC[y^u]);if(norm)for(let k=0;k<3;k++){NF[k][i]=v[k][u]*ww;NF[k+3][i]=(v[k+3][u]+v[k][u]*m)*ww;}else for(let k=0;k<4;k++)NF[k][i]=v[k][u]*ww;}}
F=NF;}
return [F.map(a=>a.reduce((t,x)=>t+x,z)),hf];}
let [f]=part(-1),X=Array(4).fill(z),holes=[];
for(let r=0;r<Math.ceil(L/2);r++)for(let c=r;c<Math.ceil(L/2);c++){let orbit=new Set;for(let i of [r,L-1-r])for(let j of [c,L-1-c]){orbit.add(i*L+j);orbit.add(j*L+i)}let [a,hf]=part(r*L+c);for(let k=0;k<4;k++)X[k]+=I(orbit.size)*hf*a[k];holes.push([r,c,orbit.size,a.map(String),String(hf)])}
let B=I(2*L*(L-1)),H=[B*f[0]-I(2)*f[3]-I(3)*X[0],B*f[1]-I(2)*f[4]-I(3)*X[1],B*f[2]-I(2)*f[5]-I(3)*X[3]];
return {f:exact?f.map(String):f,X:exact?X.map(String):X,H:exact?H.map(String):H,holes};}
function diamondLiteral(L,p){let N=L*L,B=2*L*(L-1),edges=[];const deg=(r,c)=>4-(r===0)-(c===0)-(r===L-1)-(c===L-1);
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let r=Math.floor(i/L),c=i%L,s=Math.floor(j/L),d=j%L,dr=s-r,dc=Math.abs(c-d),k=-1;if(dr+dc===1)k=Math.min(2,8-deg(r,c)-deg(s,d));else if(dr===1&&dc===1)k=3;else if(dr+dc===2&&(!dr||!dc))k=4;if(k>=0)edges.push([i,j,k]);}
let w=Array(1<<N),q=Array(1<<N),F=Array(6).fill(0n),X=Array(4).fill(0n);for(let s=0;s<w.length;s++){let v=1n,m=0,Q=0;for(let [i,j,k] of edges){let b=((s>>i)^(s>>j))&1;v*=BigInt(p[k][b]);if(k<3&&!b)m++}for(let r=1;r<L-1;r++)for(let c=1;c<L-1;c++){let i=r*L+c;Q+=1-2*(((s>>(i-L))^(s>>(i+L))^(s>>(i-1))^(s>>(i+1)))&1)}w[s]=v;q[s]=BigInt(Q);let a=v*v,b=a*q[s],c=b*q[s];F[0]+=a;F[1]+=b;F[2]+=c;F[3]+=a*BigInt(m);F[4]+=b*BigInt(m);F[5]+=c*BigInt(m)}
for(let s=0;s<w.length;s++)for(let i=0;i<N;i++){let t=s^(1<<i),v=w[s]*w[t];X[0]+=v;X[1]+=v*q[s];X[2]+=v*q[t];X[3]+=v*q[s]*q[t]}let H=[0,1,2].map((k)=>BigInt(B)*F[k]-2n*F[k+3]-3n*X[k===2?3:k]);return {f:F.map(String),X:X.map(String),H:H.map(String)};}
if(typeof module!=="undefined")module.exports={diamond,diamondLiteral};
