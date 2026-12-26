function verifyRatios(config,table){
const shapes={base:build(old,[]),extended:build(old,half)},keys=[...new Set(config.rows.map(x=>x.shape+" "+x.scale))],out=[];
function tnum(x){return Number(x[0]*10n**21n/x[1])/1e21}
function Bernstein(p,l,r){let stack=[[l,r,0]],cells=0,depth=0;while(stack.length){let[a,b,d]=stack.pop();cells++;depth=Math.max(depth,d);if(bern(p,a,b).every(x=>x[0]>=0n))continue;if(d>=18||hor(p,M(q(1,2),A(a,b)))[0]<0n)return{ok:false,cells,depth};let m=M(q(1,2),A(a,b));stack.push([a,m,d+1],[m,b,d+1])}return{ok:true,cells,depth}}
for(let key of keys){let[shape,scale]=key.split(" "),z=shapes[shape],rho=P(scale),h=D(rho,q(8)),C=A(D(z.g0,rho),M(q(3,4),M(pow(rho,2),z.m2))),contact=M(h,z.contacts[0]);for(let rs of config.radii){let R=P(rs),end=D(M(q(2),R),h);if(cmp(end,z.contacts[0])>=0n){out.push({shape,scale,R:rs,C:str(C),contact:str(contact),result:"first core contact in overlap support"});continue}
let row=table.find(x=>x.shape===shape&&x.scale===scale&&x.R===rs);if(!row||!row.lam)throw Error("missing frozen ratio");let lam=P(row.lam),poly=[q(0),M(h,pow(R,3)),M(q(-3,4),M(pow(R,2),pow(h,2))),q(0),D(pow(h,4),q(16))],cert=[];for(let n=0;n<z.pieces.length&&cmp(q(n),end)<0n;n++){let p=z.pieces[n].map((x,i)=>S(M(M(q(2),lam),x),poly[i]||q(0))),v=Bernstein(p,q(n),min(q(n+1),end));if(!v.ok)throw Error("frozen ratio fail");cert.push(v)}let best={lam,cert},mx=row.numericSample,tries=row.tries;if(!best)throw Error("ratio not proven");let ur=D(M(q(2),z.H(end)),M(q(2),R));if(ur[0]<=0n)throw Error("core endpoint");
out.push({shape,scale,R:rs,C:str(C),contact:str(contact),numericSample:mx,lam:str(best.lam),cert:best.cert,tries,U2R:str(ur)});
}}
return out;
}