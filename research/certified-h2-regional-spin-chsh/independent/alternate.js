function alt(P,rows){
// Independent direct exterior-algebra order deliberately interleaved: A↑, B↓, out↑, A↓, B↑, out↓.
const labels=['Au','Bd','Ou','Ad','Bu','Od'], basis=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)basis.push([i,j]);
const idx=new Map(basis.map((b,i)=>[b.join(','),i]));
const pos={A:[0,3],B:[4,1],O:[2,5]};
const matrix=()=>Array.from({length:15},()=>Array(15).fill(0));
function one(r,k){const M=matrix();for(let [i,b] of basis.entries()){const occ=pos[r].filter(x=>b.includes(x));if(occ.length!==1)continue;const from=occ[0],to=pos[r].find(x=>x!==from);if(k==='z'){M[i][i]=from===pos[r][0]?1:-1;continue}
const at=b.indexOf(from), c=b.filter(x=>x!==from);const insert=c.filter(x=>x<to).length;const x=[...c,to].sort((a,b)=>a-b);M[idx.get(x.join(','))][i]=(-1)**(at+insert)*(k==='y'?(from===pos[r][0]?1:-1):1)}
return M}
const mult=(a,b)=>a.map((r,i)=>r.map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0))), eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b), act=(a,v)=>a.map(r=>r.reduce((s,x,j)=>s+x*v[j],0)),check=x=>{if(!x)throw Error('assert')};
const A=['x','y','z'].map(k=>one('A',k)),B=['x','y','z'].map(k=>one('B',k));for(let a of A)for(let b of B)check(eq(mult(a,b),mult(b,a)));
const C=A.map((a,i)=>mult(a,B[i])),bell=C[0].map((r,i)=>r.map((v,j)=>-2*(v+C[2][i][j]))),dot=C[0].map((r,i)=>r.map((v,j)=>v-C[1][i][j]+C[2][i][j]));
function wedge(r,s){let i=labels.indexOf(r),j=labels.indexOf(s),v=Array(15).fill(0);v[idx.get([i,j].sort((a,b)=>a-b).join(','))]=i<j?1:-1;return v}
const u=wedge('Au','Bd'),d=wedge('Ad','Bu'),sing=u.map((x,i)=>x-d[i]);check(act(bell,sing).every((x,i)=>x===4*sing[i]));check(act(dot,sing).every((x,i)=>x===-3*sing[i]));check(act(bell,u).reduce((s,x,i)=>s+x*u[i],0)===2);check(act(dot,u).reduce((s,x,i)=>s+x*u[i],0)===-1);
for(let [i,b] of basis.entries())if(pos.A.filter(x=>b.includes(x)).length!==1||pos.B.filter(x=>b.includes(x)).length!==1){check(bell.every(r=>r[i]===0));check(dot.every(r=>r[i]===0));}
for(let a of [-1,1])for(let b of [-1,1])for(let c of [-1,1])for(let d of [-1,1])check(Math.abs(a*c+a*d+b*c-b*d)===2);
const q=s=>{let [n,d]=s.split('/').map(BigInt);return[n,d??1n]},eqf=(a,b)=>a[0]*b[1]===b[0]*a[1],strict=p=>2n*p[0]*p[0]>p[1]*p[1],D=10n**12n;
let out=[];for(let a of P){let cases=a.radii.map(r=>({region:'balls',radius:r.radius,p:r.ground_all_single_lower,old:r.old_same_radius_all}));cases.push({region:'halfspaces',radius:null,p:a.ground_opposite_halfspace_lower,old:null});
for(let c of cases){let got=rows.rows.find(r=>r.id===a.id&&r.radius===c.radius&&r.region===c.region);check(!!got);let p=q(c.p),s=q(got.CHSHLower),dot=q(got.regionalSpinDotUpper),z=q(got.regionalZPauliCorrelationUpper);check(p[0]>0n&&p[0]<=p[1]);check(eqf(p,q(got.oneEachLower)));check(eqf(dot,[-3n*p[0],4n*p[1]]));check(eqf(z,[-p[0],p[1]]));check(s[0]>=0n);
// Direct square comparison to 2 sqrt2 p, no root evaluation. Verify exact floor at 10^-12.
check(s[0]*s[0]*p[1]*p[1]<=8n*p[0]*p[0]*s[1]*s[1]);const nn=s[0]*D+s[1],dd=s[1]*D;check(nn*nn*p[1]*p[1]>8n*p[0]*p[0]*dd*dd);check((s[0]*D)%s[1]===0n);
let flag=strict(p),old=c.old===null?null:strict(q(c.old));check(flag===got.strict&&old===got.oldSameRadiusBellSufficient&&(flag&&old===false)===got.rescue);check(got.conditionalSpinSingletProbability==='1');out.push({id:a.id,region:c.region,radius:c.radius,strict:flag,old,rescue:got.rescue,CHSHLower:got.CHSHLower})}}
return {rows:out,counts:{rows:out.length,strict:out.filter(x=>x.strict).length,nonwins:out.filter(x=>!x.strict).length,oldMatched:out.filter(x=>x.old!==null).length,rescue:out.filter(x=>x.rescue).length},controls:{modeOrder:labels,fockStates:basis.length,evenCommutation:9,localFailureZero:true,singletEigen:[4,-3],productExpectation:[2,-1],classicalExtremes:16}};
}