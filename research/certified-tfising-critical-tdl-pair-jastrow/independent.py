const fs=require('fs');const f=(L,weights,wire,hole,axial)=>{
const n=1<<L,c=L>>1,one=1n,zero=0n;const w=weights.map(x=>BigInt(x)**2n);if(!axial)w.push(1n,1n);const need=(x,m)=>{if(!x)throw Error(m)};
const bit=(m,i)=>(m>>i)&1,eq=(a,i,b,j)=>bit(a,i)===bit(b,j),inside=(x,y)=>x>=0&&x<L&&y>=0&&y<L,dirs=[[1,0,0],[0,1,0],[1,1,1],[1,-1,1],[2,0,2],[0,2,2]].slice(0,axial?6:4);
let row=Array.from({length:L},()=>[]),near=Array.from({length:L},()=>[]),far=Array.from({length:L},()=>[]);
const deleted=(x,y)=>hole&&x===c&&y===c;
for(let x=0;x<L;x++)for(let y=0;y<L;y++)for(let [dx,dy,k] of dirs){let xx=x+dx,yy=y+dy;if(inside(xx,yy)&&!deleted(x,y)&&!deleted(xx,yy)){if(dx===0)row[x].push([y,yy,k]);else (dx===1?near:far)[xx].push([y,yy,k]);}if(wire&&!deleted(x,y))for(let s of [-1,1])if(!inside(x+s*dx,y+s*dy))row[x].push([y,-1,k]);}
let R=row.map(E=>Array.from({length:n},(_,t)=>E.reduce((z,[i,j,k])=>z*w[2*k+(bit(t,i)===(j<0?0:bit(t,j))?0:1)],one)));
const pc=Array.from({length:n},(_,i)=>{let v=0;while(i){v++;i&=i-1}return v}),lo=(1<<(L-1))-1;
const table=(E)=>{let m=[0,0,0];for(let [i,j,k]of E)m[k]++;return Array.from({length:m[0]+1},(_,a)=>Array.from({length:m[1]+1},(_,b)=>w[0]**BigInt(m[0]-a)*w[1]**BigInt(a)*w[2]**BigInt(m[1]-b)*w[3]**BigInt(b)))};
const K=near.map(table);
function nk(i,a,b){let u=pc[a^b],v=pc[(a^(b>>1))&lo]+pc[((a>>1)^b)&lo];if(hole&&i===c){u-=eq(a,c,b,c)?0:1;v-=eq(a,c-1,b,c)?0:1;v-=eq(a,c+1,b,c)?0:1}return K[i][u][v]}
function ftransform(a,del){let v=a.slice();for(let k=L-1;k>=0;k--){let step=1<<k,u0=del&&k===c?one:w[4],u1=del&&k===c?one:w[5];for(let j=0;j<n;j+=2*step)for(let l=0;l<step;l++){let x=v[j+l],y=v[j+l+step];v[j+l]=u0*x+u1*y;v[j+l+step]=u1*x+u0*y}}return v}
let Z=zero,O=zero;
if(!axial){let v=R[0].slice();for(let i=1;i<=c;i++){let u=Array(n).fill(zero);for(let b=0;b<n;b++){let z=zero;for(let a=0;a<n;a++)z+=v[a]*nk(i,a,b);u[b]=z*(i===c?one:R[i][b])}v=u}
for(let s=0;s<n;s++){let x=R[c][s]*v[s]*v[s];Z+=x;O+=eq(s,c,s,c+1)?x:-x}}
else { // alternate symmetric seam: message from rows 0..c-1 INTO fixed center, excluding center row weight.
let F=Array.from({length:n},(_,t)=>Array.from({length:n},(_,s)=>R[0][s]*nk(1,s,t)*R[1][t]));
for(let i=2;i<=c;i++){let G=Array.from({length:n},()=>Array(n));for(let t=0;t<n;t++){let z=ftransform(F[t],hole&&i===c);for(let u=0;u<n;u++)G[u][t]=z[u]*nk(i,t,u)*(i===c?one:R[i][u])}F=G}
for(let s=0;s<n;s++){let z=ftransform(F[s],false),q=zero;for(let t=0;t<n;t++)q+=F[s][t]*z[t];let x=R[c][s]*q;Z+=x;O+=eq(s,c,s,c+1)?x:-x}}
return[Z.toString(),O.toString()]};
const names=["exact3.log","axial2_exact5.log","exact9.log","baseline11.log","exact11.log","axial2_exact9.log","axial2_base9.log"];
for(const name of names){let [header,...rows]=fs.readFileSync(name,'utf8').trim().split("\n"),[L,...w]=header.split(" ").slice(1).map(Number),v=Object.fromEntries(rows.map(x=>x.split(" ")));let ax=w.length===6;let[Z,O]=f(L,w,false,false,ax),[W]=f(L,w,true,false,ax),[H]=f(L,w,true,true,ax);let xn=BigInt(H)*w.reduce((p,x)=>p*BigInt(x),1n)**4n;if(Z!==v.Zf||O!==v.Zzz||W!==v.Zw||H!==v.Zh||xn.toString()!==v.Xnum)throw Error(name+" mismatch");console.log(name,"all five integers PASS");}
const data=JSON.parse(fs.readFileSync("rows.json","utf8")),gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},F=(a,b)=>{let g=gcd(a,b);return[a/g,b/g]},p=x=>{let[a,b="1"]=String(x).split("/");return F(BigInt(a),BigInt(b))},eq=(a,b)=>a[0]*b[1]===b[0]*a[1];
for(let r of data){let[, ...ls]=fs.readFileSync(r.log,'utf8').trim().split("\n"),v=Object.fromEntries(ls.map(x=>[x.split(" ")[0],BigInt(x.split(" ")[1])]));let z=F(v.Zzz,v.Zf),x=F(v.Xnum,v.Zw),U=F(-100000n*z[0]*x[1]-152219n*x[0]*z[1],50000n*z[1]*x[1]);let up=F(U[0]*10n**11n/U[1],10n**11n);if(!eq(z,p(r.ZZ_L))||!eq(x,p(r.X_L))||!eq(U,p(r.energy_U_raw))||!eq(up,p(r.energy_U)))throw Error(r.log);console.log(r.log,"exact directed upper",up.join("/"),"PASS")}
