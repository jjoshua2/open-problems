
function numeric(par,free=[]){
let J=20+free.length, roots=par.slice(0,7),cs=par.slice(7).map(x=>8*x);
function conv(a,b){let r=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return r}
let B=[1];for(let a of roots)B=conv(conv(B,[.5,-a,.5]),[.5,-a,.5]);
let cols=[];for(let i=0;i<7+free.length;i++){let d=J-(B.length-1)/2;cols.push([...Array(d).fill(0),...B,...Array(d).fill(0)]);B=conv(B,[-.5,1,-.5])}
function knots(b){let a=Array(2*J+7).fill(0),coef=[1,-6,15,-20,15,-6,1];for(let i=0;i<b.length;i++)for(let k=0;k<=6;k++)a[i+6-k]+=b[i]*coef[k];return a}
function der(k,s,d){let sum=0;for(let i=Math.floor(s+J+3)+1;i<k.length;i++)sum+=k[i]*(i-J-3-s)**(6-d);return sum*[1/720,-1/120,1/24][d]}
let ks=cols.map(knots),rows=[cols.map(c=>c.reduce((s,v)=>s+v,0)),...cs.flatMap(s=>[ks.map(k=>der(k,s,0)),ks.map(k=>der(k,s,1))])],m=rows.map((r,i)=>[...r.slice(0,7),(i===0?1:0)-free.reduce((s,v,j)=>s+v*r[7+j],0)]);
for(let j=0;j<7;j++){let k=j;for(let i=j+1;i<7;i++)if(Math.abs(m[i][j])>Math.abs(m[k][j]))k=i;[m[k],m[j]]=[m[j],m[k]];let v=m[j][j];if(Math.abs(v)<1e-30)return null;for(let i=j;i<8;i++)m[j][i]/=v;for(let i=j+1;i<7;i++){let v=m[i][j];for(let k=j;k<8;k++)m[i][k]-=v*m[j][k]}}
let a=Array(7).fill(0);for(let j=6;j>=0;j--)a[j]=m[j][7]-a.slice(j+1).reduce((s,v,k)=>s+v*m[j][j+1+k],0);a.push(...free);
let b=Array.from({length:2*J+1},(_,i)=>cols.reduce((s,c,j)=>s+c[i]*a[j],0)),k=knots(b);
let g0=(66*b[J]+52*b[J+1]+2*b[J+2])/15,m2=(.5+2*b.slice(J+1).reduce((s,v,i)=>s+(i+1)**2*v,0))/64;
let H=s=>der(k,s,0),Hp=s=>der(k,s,1),H2=s=>der(k,s,2),Q=s=>a.reduceRight((v,c)=>v*s+c,0);
return {J,cs,g0,m2,H,Hp,H2,Q,a,b};}
function root(v,rho,c=.895929255149){let B=2*(v.g0/rho+.75*rho*rho*v.m2-c);if(B<=0)return -1;let l=0,r=rho*v.cs[0]/8;for(let i=0;i<35;i++){let m=(l+r)/2;if(2*v.H(8*m/rho)/m>B)l=m;else r=m}return l}
function valid(v,tol=1e-9){if(!v||v.g0<=0||v.m2<=0)return false;for(let i=0;i<=200;i++)if(v.Q(i/100)<-tol)return false;for(let i=0;i<=4*(v.J+3);i++)if(v.H(i/4)<-tol)return false;for(let s of v.cs)if(v.H2(s)<-tol)return false;for(let i=0;i<=80;i++)if(v.H2(i*v.cs[0]/80)<-tol)return false;return Math.abs(v.H(0)-.5)<1e-5}
function score(v,c=.895929255149){let l=1.4,r=1.9;for(let i=0;i<30;i++){let x=(2*l+r)/3,y=(l+2*r)/3;if(root(v,x,c)<root(v,y,c))l=x;else r=y}let rho=(l+r)/2;return [root(v,rho,c),rho]}

function screen(){
let p=[-.989879,-.906603,-.751100,-.602524,-.225999,.085618,.609645,1.133376,1.838980,2.219489],base=p.slice(),free=[],best=score(numeric(p))[0],trail=[],nt=0,nvalid=0;
for(let step of [.02,.01,.005,.0025,.00125,.000625]){for(let sweep=0;sweep<3;sweep++){let wins=0;for(let j=0;j<10;j++){let winner=null;for(let sign of [-1,1]){let z=p.slice();z[j]+=sign*step*(j<7?1:.7);let v=numeric(z);nt++;if(!valid(v,1e-12))continue;nvalid++;let sc=score(v);if(sc[0]>best+1e-9){best=sc[0];winner=z}}if(winner){p=winner;wins++}}trail.push([step,sweep,best,wins]);if(!wins)break}}
return {p,free,best,scale:score(numeric(p))[1],trail,nt,nvalid,base:score(numeric(base))};}
function held(z,I){let v=numeric(z.p);let f=s=>{let a=s.split('/').map(Number);return a[0]/(a[1]||1)};return I.rows.map(r=>{let c=f(r.c),rho=f(r.scale),sc=score(v,c);return {id:r.id||null,rs:r.rs,fixed:root(v,rho,c),betterScale:sc,old:f(r.mean_D_lower)}})}
