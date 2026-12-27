function refinedAudit(input,prior){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){let t=a%b;a=b;b=t}return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error("zero");let g=gcd(a,b);return[a/g,b/g]},A=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>q(x[0]*y[1],x[1]*y[0]),sum=a=>a.reduce(A,q(0)),str=x=>x.join("/"),cmp=(x,y)=>x[0]*y[1]-x[1]*y[0],mmin=a=>a.reduce((x,y)=>cmp(x,y)<0n?x:y),F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),tick=x=>[F(x[0]*10n**12n,x[1]),C(x[0]*10n**12n,x[1])].map(String),abs=x=>x<0n?-x:x;
let L=q(-7292776419183n,10n**12n),goal=S(q(-7992682587325n,10n**12n),q(-1,2)),U=q(-7455681657538n,10n**12n);
let geometry=[[13,20],[13,24],[14,32],[12,20],[20,9],[16,32],[20,40]].map(([R,w])=>{let B=R+w,loss=q(30,8*w*w),one=A(S(L,q(3,R)),q(2,R+B)),two=S(q(-9,2),q(6,R)),three=q(-9,R),outside=S(mmin([one,two,three]),loss),inside=A(goal,loss);return {R,w,B,delta:str(loss),one:str(one),two:str(two),three:str(three),extTick:tick(outside),marginTick:tick(S(outside,goal)),interiorGateTick:tick(inside),passExterior:cmp(outside,goal)>0n}});
function diagPiv(m){let a=m.map(r=>r.map(z=>z.slice())),piv=[];for(let i=0;i<a.length;i++){let v=a[i][i];if(v[0]<=0n)throw Error("SPD");piv.push(v);for(let j=i+1;j<a.length;j++)for(let k=i+1;k<a.length;k++)a[j][k]=S(a[j][k],D(M(a[j][i],a[i][k]),v));}return piv;}
function root(n){let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m;}return a;}
let trial=input[2],old=prior[2];if(trial.scale!==1e6||trial.basis.length!==25||trial.q.length!==25||old.U12!=="-7455681657538")throw Error("prior shape");
let norms=[],Aminus=[],det2=[];
for(let x of trial.basis){let [a,b,c,d,e,f]=x.map(BigInt),m=[[a,b,c],[b,d,e],[c,e,f]],p=diagPiv(m.map((r,i)=>r.map((x,j)=>q(x-(i===j?40000n:0n)))));Aminus.push(p.map(str));
let d2=diagPiv(m.map(r=>r.map(x=>q(2n*x)))).reduce(M,q(1));if(d2[1]!==1n)throw Error("int determinant");det2.push(str(d2));norms.push(q(10n**27n,d2[0]*root(d2[0])));
}
let vs=trial.q.map(x=>abs(BigInt(x))),totalQ=vs.reduce((s,x)=>s+x,0n),weighted=sum(norms.map((v,j)=>M(v,q(vs[j])))),N=q(BigInt(old.N[0]),10n**45n),tailCoef=D(M(q(18n*totalQ),weighted),N);
let X=q(676,25),ep=q(1),term=q(1);for(let j=1;j<=80;j++){term=D(M(term,X),q(j));ep=A(ep,term)}
let tail=D(tailCoef,ep),delta=q(5,36),L0=q(-7803,1000);if(cmp(tail,q(1))>=0n||cmp(U,L0)<0n)throw Error("cutoff domain");
let cut=A(U,D(M(A(S(U,L0),delta),tail),S(q(1),tail))),optimistic=A(goal,q(3n*314n*314n,8n*81n*10000n));
return {geometry,cutoff:{start:26,width:3,ball:29,alpha:"1/25",norms:norms.map(str),Nlower:str(N),tailCoeff:str(tailCoef),tailProbTick:tick(tail),tailGlobalLowerTick:tick(L0),compactUUpperTick:tick(cut),interiorGateEvenExactPiLowerTick:tick(optimistic),strictObstructionMarginTick:tick(S(optimistic,cut))},Aminus,det2}
}
function independentNorm(input,prior) {
const Q=10n**70n,F=(x,y)=>x/y-(x<0n&&x%y?1n:0n),C=(x,y)=>-F(-x,y),root=n=>{let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m}return a;},scale=(x,t)=>t>=0n?[x[0]*t,x[1]*t]:[x[1]*t,x[0]*t],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]];
let t=input[2],mat=t.basis.map(x=>{let[a,b,c,d,e,f]=x.map(BigInt);return [[a,b,c],[b,d,e],[c,e,f]]}),perm=m=>[1,0,2].map(i=>[1,0,2].map(j=>m[i][j])),det=m=>m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);
function overlap(a,b){let s=a.map((r,i)=>r.map((x,j)=>x+b[i][j])),d=det(s);if(d<=0n)throw Error("det"); // det actual d/1e18; overlap=1e27/sqrt(d^3)
let num=10n**54n*Q**2n,den=d**3n,lo=root(num/den),up=lo+(lo*lo*den===num?0n:1n);return[lo,up];}
let N=[0n,0n],count=0;
for(let i=0;i<mat.length;i++)for(let j=0;j<mat.length;j++){let z=sub(overlap(mat[i],mat[j]),overlap(mat[i],perm(mat[j])));N=add(N,scale(z,BigInt(t.q[i])*BigInt(t.q[j])));count+=2;}
let [a,b]=prior[2].N.map(BigInt).map(x=>x*10n**25n);return {N:N.map(String),contained:N[0]>=a&&N[1]<=b,count,positive:N[0]>0n};
}