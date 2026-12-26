function frank(D,base,steps=8){
let m=2,N=D.shells.at(-1)*m,h=Number(D.unit)/m,pi=Math.PI,n=3/(4*pi),C=[184,204,204].map(x=>2*x),F=D.F.map(k=>k.map(a=>a.map(r=>r.map(x=>x/D.scale_den)))),fields=[],K=Array.from({length:3},()=>new Float64Array(N*N));
for(let i=0;i<N;i++){let x=(i+.5)/m,k=D.shells.findLastIndex(a=>a<=x),u=(x-D.shells[k])/(D.shells[k+1]-D.shells[k]);fields.push(F.map((a,b)=>a.map((r,j)=>r.map(v=>(v[k]*(1-u)+v[k+1]*u)*(b===0?base.norm[j]:1))).flat()))}
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let r=0;r<3;r++){let a=fields[i],b=fields[j],v=0;for(let k=3*r;k<3*r+3;k++)v+=a[0][k]*b[2][k]-a[2][k]*b[0][k];K[r][i*N+j]=K[r][j*N+i]=v*v}
let old=Array.from({length:3},(_,r)=>Array.from({length:2*N},(_,i)=>+(i>=C[r]))),w=old.map(a=>a.slice()),Y=base.Y.slice(),dr=Array(N).fill(0),scale=2/n*h/(2*pi*pi),coef=h/(2*pi*pi);
function pref(V){return V.map(w=>{let p=[0];for(let i=0;i<w.length;i++)p.push(p.at(-1)+w[i]*(2*i+1)*h*h/2);return p})}
let init=pref(old),history=[];
function calc(V){let p=pref(V),R=Array(N).fill(0);for(let i=0;i<N;i++)for(let j=0;j<N;j++){let lo=Math.abs(i-j),hi=i+j+1,t=(j+.5)*h;for(let r=0;r<3;r++)R[i]+=t*K[r][i*N+j]*(p[r][hi]-p[r][lo]-init[r][hi]+init[r][lo])}return R.map(x=>coef*x)}
function objective(v){let s=0;for(let i=0;i<N;i++)s+=(i+.5)*h*(v[i]/2-(Math.max(0,Y[i]+v[i])-Math.max(0,Y[i])));return scale*s}
for(let it=0;it<steps;it++){
let occ=Y.map((x,i)=>+(x+dr[i]>0)),diff=Array.from({length:3},()=>new Float64Array(2*N+1));for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){let a=(1-occ[i]-occ[j])*(i+.5)*(j+.5)*h*h;if(!a)continue;let lo=j-i,hi=i+j+1;for(let r=0;r<3;r++){let v=a*K[r][i*N+j];diff[r][lo]+=v;diff[r][hi]-=v}}
let cand=[],gap=0;for(let r=0;r<3;r++){let z=0,a=[];for(let k=0;k<2*N;k++){z+=diff[r][k];let v=z*(2*k+1)*h*h*h*h/2*2/n/(2*pi*pi)**2;let x=+(v>0);a.push(x);gap+=v*(x-w[r][k])}cand.push(a)}
let target=calc(cand),direction=target.map((x,i)=>x-dr[i]),der=a=>direction.reduce((s,x,i)=>s+(i+.5)*h*x*(.5-(Y[i]+dr[i]+a*x>0?1:0)),0)*scale;let l=0,u=1;if(der(1)>0)l=u=1;else for(let k=0;k<40;k++){let a=(l+u)/2;if(der(a)>0)l=a;else u=a}let alpha=(l+u)/2,oldGain=objective(dr);let zz=dr.map((x,i)=>x+alpha*direction[i]);if(objective(zz)<oldGain-1e-12)throw Error('line search');dr=zz;w=w.map((v,r)=>v.map((x,k)=>(1-alpha)*x+alpha*cand[r][k]));history.push({it,alpha,gain:objective(dr),linearUpper:oldGain+gap});if(alpha<1e-9)break}
return{history,finalGain:objective(dr),weightRanges:w.map(a=>{let p=[],v=null;for(let i=0;i<a.length;i++){if(v===null||Math.abs(a[i]-v)>1e-12){p.push([i,a[i]]);v=a[i]}}return p})}
}