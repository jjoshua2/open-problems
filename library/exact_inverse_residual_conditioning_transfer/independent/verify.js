function matrix(inputs,digits){
const P=10n**BigInt(digits),N=237,G=172336879396n,den=128n*10n**22n,p=inputs.arms[0].p,q=inputs.arms[0].q.map(BigInt),fd=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cd=(a,b)=>-fd(-a,b),scale=(x,n,d=1n)=>n>=0n?[fd(x[0]*n,d),cd(x[1]*n,d)]:[fd(x[1]*n,d),cd(x[0]*n,d)],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],zero=[0n,0n];
if(p.length!==N||q.length!==N||new Set(p.map(x=>x.join())).size!==N||p.some(x=>x.length!==30||x.some(y=>!Number.isSafeInteger(y)||y<0)||x.reduce((a,b)=>a+b,0)!==16))throw Error('bank');
let expCache=new Map();
function exp(t){if(expCache.has(t))return expCache.get(t);let z=G*G*BigInt(t),lo=P,hi=P,num=1n,dd=1n;for(let j=1n;j<=170n;j++){num*=z;dd*=den*j;lo+=fd(P*num,dd);hi+=cd(P*num,dd);}
if(2n*z>=172n*den)throw Error('tail');hi+=cd(2n*P*num*z,dd*den*171n);let v=[fd(P*P,hi),cd(P*P,lo)];expCache.set(t,v);return v;}
function literal(a,b){let d=[0,0,0],m=0;for(let x=0;x<30;x++){let u=a[x],v=b[x];m+=u*v;d[0]+=(u-v)**2;d[1]+=(u-b[(x+29)%30])**2;d[2]+=(u-b[(x+1)%30])**2;}let S=exp(d[0]),H=add(scale(S,G*G*BigInt(m-16*(a[0]+b[0])),den),neg(add(exp(d[1]),exp(d[2]))));return[S,H];}
let S=[],H=[],norm=zero,energy=zero;for(let i=0;i<N;i++){let a=[],b=[];for(let j=0;j<=i;j++){let [s,h]=literal(p[i],p[j]),z=q[i]*q[j]*(i===j?1n:2n);a.push(s);b.push(h);norm=add(norm,scale(s,z));energy=add(energy,scale(h,z));}S.push(a);H.push(b);}
let ticks=[fd(energy[0]*10n**12n,norm[0]),cd(energy[1]*10n**12n,norm[1])];if(norm[0]<=0n||energy[1]>=0n)throw Error('ray');return {S,H,norm,energy,ticks,cache:expCache.size,P,shift:m=>S.map((row,i)=>row.map((x,j)=>add(H[i][j],scale(x,-m,1000000n)))),qForm:m=>add(energy,scale(norm,-m,1000000n))};
}
function independentFactor(A,P){
const n=A.length,abs=x=>x<0n?-x:x,fd=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cd=(a,b)=>-fd(-a,b),max=a=>a.reduce((s,x)=>x>s?x:s),min=a=>a.reduce((s,x)=>x<s?x:s),str=a=>a.map(String);
let I=A.map(r=>r.map(x=>x.slice())),pivots=[],updates=0,stop;
function divide([lo,hi],[a,b]){if(a<=0n)throw Error('pivot');return[fd(P*lo,lo<0n?a:b),cd(P*hi,hi>0n?a:b)];}
function times(a,b){let t=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[fd(min(t),P),cd(max(t),P)];}
for(let k=0;k<n;k++){let d=I[k][k];pivots.push(str(d));if(d[0]<=0n){stop={pass:false,bad:k,negative:d[1]<0n,pivots,updates};break;}let c=Array.from({length:n-k-1},(_,i)=>divide(I[i+k+1][k],d));for(let j=k+1;j<n;j++)for(let i=j;i<n;i++){let x=times(c[i-k-1],I[j][k]),y=I[i][j];I[i][j]=[y[0]-x[1],y[1]-x[0]];updates++;}}
const direct=stop||{pass:true,pivots,updates};
let B=A.map(r=>r.map(x=>(x[0]+x[1])/2n)),L=Array.from({length:n},(_,i)=>Array.from({length:i+1},(_,j)=>i===j?P:0n)),d=[],proposalUpdates=0;
for(let k=0;k<n;k++){let v=B[k][k];d.push(v);if(v<=0n)return {direct,rescue:{pass:false,pointBad:k,pivots:str(d),proposalUpdates}};for(let i=k+1;i<n;i++)L[i][k]=B[i][k]*P/v;for(let j=k+1;j<n;j++)for(let i=j;i<n;i++){B[i][j]-=L[i][k]*B[j][k]/P;proposalUpdates++;}}
const M=Array.from({length:n},(_,i)=>Array.from({length:i+1},(_,j)=>i===j?P:0n));let inverseTerms=0;
for(let i=1;i<n;i++)for(let j=0;j<i;j++){let sum=0n;for(let k=j;k<i;k++){sum+=L[i][k]*M[k][j];inverseTerms++;}M[i][j]=-sum/P;}
const LP=L.map(r=>r.map((v,i)=>v*d[i])),row=Array(n).fill(0n),col=Array(n).fill(0n),er=Array(n).fill(0n),ec=Array(n).fill(0n),err=Array(n).fill(0n),nor=Array(n).fill(0n);let inverseChecks=0,factorChecks=0;
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=abs(M[i][j]);row[i]+=v;col[j]+=v;let z=0n;for(let k=j;k<=i;k++){z+=L[i][k]*M[k][j];inverseChecks++;}z=abs(z-(i===j?P*P:0n));er[i]+=z;ec[j]+=z;
let x=0n;for(let k=0;k<=j;k++){x+=LP[i][k]*L[j][k];factorChecks++;}let a=A[i][j],e=max(a.map(t=>abs(t*P*P-x))),b=max(a.map(abs));err[i]+=e;nor[i]+=b;if(i!==j){err[j]+=e;nor[j]+=b;}}
let rr=max(row),rc=max(col),eR=max(er),eC=max(ec),E=max(err),dmin=min(d),left=dmin*(P*P-eR)*(P*P-eC),right=E*rr*rc,pass=dmin>0n&&eR<P*P&&eC<P*P&&left>right,low=pass?fd(left-right,rr*rc*P*P):0n;
return {direct,rescue:{pass,minD:String(dmin),rr:String(rr),rc:String(rc),er:String(eR),ec:String(eC),errmax:String(E),left:String(left),right:String(right),scaledEigenLower:String(low),scaledNormUpper:String(max(nor)),pivots:str(d),Rr:str(row),Rc:str(col),Er:str(er),Ec:str(ec),errors:str(err),proposalUpdates,inverseTerms,inverseChecks,factorChecks}};}
const fs=require('fs'),p=JSON.parse(fs.readFileSync(process.argv[2])),digits=Number(process.argv[3]),m=matrix(p,digits),out=[];for(let [i,t]of ["Gram",-6117100n,-6117034n,-6117030n].entries()){let r=independentFactor(i===0?m.S:m.shift(t),m.P);out.push({name:String(t),...r,qForm:i?m.qForm(t).map(String):undefined});}console.log(JSON.stringify({digits,n:237,N:m.norm.map(String),H:m.energy.map(String),ticks:m.ticks.map(String),cache:m.cache,tests:out},null,2));