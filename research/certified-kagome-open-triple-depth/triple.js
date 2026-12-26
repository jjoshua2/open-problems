function triple(raw,geos,co){
const G=BigInt(raw.G),E=BigInt(raw.E),p=raw.outs[0],B=p.Bm.map(r=>r.map(BigInt)),Q=p.Qm0.map((r,i)=>r.map((x,j)=>BigInt(x)+BigInt(p.Qm1[i][j]))),n=11,ck=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce((s,x)=>s+x,0n),F=(a,b)=>{const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;let g=gcd(a,b);return(a/g)+'/'+(b/g)},ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b,S=10n**12n;
ck(raw.outs.length===1&&p.seam.length===5&&sum(B.flat())===BigInt(p.B)&&sum(p.Qm0.flat().map(BigInt))===BigInt(p.Q0)&&sum(p.Qm1.flat().map(BigInt))===BigInt(p.Q1),'prior matrix guard');
let Gn=Array.from({length:n},()=>Array(n).fill(0n)),Hn=Gn.map(r=>r.slice());Gn[0][0]=G**3n;Hn[0][0]=3n*E*G*G;
for(let a=0;a<2;a++)for(let i=0;i<5;i++){let l=1+a*5+i;Hn[l][0]=Hn[0][l]=-G*sum(B[i]);for(let j=0;j<5;j++){let r=1+a*5+j;Gn[l][r]=G*B[i][j];Hn[l][r]=G*Q[i][j]+E*B[i][j]}}
ck(Gn.every((r,i)=>r.every((x,j)=>x===Gn[j][i]))&&Hn.every((r,i)=>r.every((x,j)=>x===Hn[j][i])),'symmetric');
const quad=(M,v)=>sum(v.map((x,i)=>x*sum(v.map((y,j)=>y*M[i][j])))),rows=[];
for(let [name,v0]of Object.entries(co)){let v=v0.map(BigInt);ck(v.length===11,'coeff length');let den=quad(Gn,v),num=quad(Hn,v);ck(den>0n,'positive norm');let site=ceil(S*num,216n*den),r={name,v:v.map(String),num:String(num),den:String(den),site:F(num,216n*den),siteUpper:String(site),transfer:[]};
for(let g of geos){ck(JSON.stringify(g.tileEdges)===JSON.stringify(raw.g.tileEdges)&&JSON.stringify(g.pattern)===JSON.stringify(p.seam),'matched geometry');if(!g.openCompatible){r.transfer.push({L:g.L,rejected:'closing seam is internal, open triple contraction invalid'});continue;}ck(g.groups*54===g.N&&g.internal+g.selected+g.outer===2*g.N&&g.closing===0,'full cover');let gap=-410000000000n-site;let rawn=ceil(S*num*BigInt(g.groups),den);r.transfer.push({L:g.L,N:g.N,siteUpper:String(site),rawUpper:String(rawn),depth6:gap>0n,sufficientT:String(gap>0n?gap*10n/7n:0n)});}
rows.push(r);}
const piv=M=>{let a=M.map(r=>r.slice()),p=1n,o=[];for(let k=0;k<n;k++){let q=a[k][k];ck(q>0n,'SPD');o.push(String(q));for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){let z=a[i][j]*q-a[i][k]*a[k][j];ck(z%p===0n,'div');a[i][j]=z/p;}p=q;}return o;};let lower=-411360185n,gp=piv(Gn),hp=piv(Hn.map((r,i)=>r.map((x,j)=>10n**9n*x-216n*lower*Gn[i][j])));
return {Gn:Gn.map(r=>r.map(String)),Hn:Hn.map(r=>r.map(String)),rows,lowerSite9:String(lower),gramPiv:gp,shiftPiv:hp};}
module.exports=triple;
