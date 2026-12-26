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

const check=(x,m)=>{if(!x)throw Error(m)},eq=(a,b)=>cmp(a,b)===0n,la=(a,b)=>{let r=Array(a.length+b.length-1).fill(q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]=A(r[i+j],M(a[i],b[j]));return r};
function shape(params,free){let J=20+free.length,cs=params.slice(7).map(x=>M(P(x),q(8))),b=[q(1)];for(let a of params.slice(0,7).map(P)){let r=[q(1,2),N(a),q(1,2)];b=la(la(b,r),r)}let cols=[];for(let i=0;i<7+free.length;i++){let d=J-(b.length-1)/2;cols.push([...Array(d).fill(q(0)),...b,...Array(d).fill(q(0))]);b=la(b,[q(-1,2),q(1),q(-1,2)])}
function knots(b){let a=Array(2*J+7).fill(q(0));for(let i=0;i<b.length;i++)for(let k=0;k<=6;k++)a[i+6-k]=A(a[i+6-k],M(b[i],q((-1n)**BigInt(k)*comb(6,k))));return a}
function deriv(kn,s,k){let o=q(0);for(let i=0;i<kn.length;i++){let t=S(q(i-J-3),s);if(t[0]>0n)o=A(o,M(kn[i],pow(t,6-k)))}return M(o,q((-1n)**BigInt(k),fac[6-k]))}
let ks=cols.map(knots);let m=[cols.map(sum),...cs.flatMap(s=>[ks.map(k=>deriv(k,s,0)),ks.map(k=>deriv(k,s,1))])].map((r,i)=>[...r.slice(0,7),S(q(i===0?1:0),sum(free.map((s,j)=>M(P(s),r[7+j]))))]);
for(let j=6;j>=0;j--){let k=m.findIndex((r,i)=>i<=j&&r[j][0]!==0n);check(k>=0,"pivot");[m[j],m[k]]=[m[k],m[j]];let v=m[j][j];m[j]=m[j].map(x=>D(x,v));for(let i=0;i<j;i++){let v=m[i][j];m[i]=m[i].map((x,z)=>S(x,M(v,m[j][z])))}}
let cf=[];for(let j=0;j<7;j++)cf.push(S(m[j][7],sum(cf.map((v,i)=>M(v,m[j][i])))));cf.push(...free.map(P));b=Array.from({length:2*J+1},(_,i)=>sum(cols.map((c,j)=>M(c[i],cf[j]))));let kn=knots(b);
check(eq(sum(b),q(1))&&eq(deriv(kn,q(0),0),q(1,2))&&cs.every(s=>!deriv(kn,s,0)[0]&&!deriv(kn,s,1)[0]),"contact");
let bounds=[];for(let n=0;cmp(q(n),cs[0])<0n;n++){let l=q(n),r=min(q(n+1),cs[0]);let z=Array.from({length:5},(_,k)=>D(sum(kn.map((v,i)=>{let t=q(i-J-3);return cmp(t,l)>0n?M(v,M(pow(S(t,l),4-k),pow(S(t,r),k))):q(0)})),q(24)));check(z.every(v=>v[0]>=0n),"Bernstein");bounds.push(z.map(str))}
let g0=M(q(-8),deriv(kn,q(0),1)),m2=D(sum(b.map((v,i)=>M(v,q(2*(i-J)**2+1,2)))),q(64)),L=D(sum(b.map((v,i)=>M(abs(v),q(2*(i-J)**2+1,2)))),q(64));
return {J,kn,b,cs,H:s=>deriv(kn,s,0),Hp:s=>deriv(kn,s,1),g0,m2,L,bounds};}

const roots=["-.987","-.902","-.753","-.582","-.191",".101",".62394","1.1422","1.871","2.245"],free=["-1.078496",".509093","-.309343"];
function alternateRatio(config,table){
let shapes={base:shape(roots,[]),extended:shape(roots,free)},out=[],cells=0;
function prod(a,b){let n=a.length-1,m=b.length-1,z=Array(n+m+1).fill(q(0));for(let i=0;i<=n;i++)for(let j=0;j<=m;j++)z[i+j]=A(z[i+j],M(M(a[i],b[j]),q(comb(n,i)*comb(m,j),comb(n+m,i+j))));return z}
function split(v){let a=[v[0]],b=[v.at(-1)];while(v.length>1){v=v.slice(1).map((x,i)=>D(A(x,v[i]),q(2)));a.push(v[0]);b.push(v.at(-1))}return[a,b.reverse()]}
function prove(v){let st=[[v,0]],cells=0,depth=0;while(st.length){let[a,d]=st.pop();cells++;depth=Math.max(depth,d);if(a.every(x=>x[0]>=0n))continue;if(d>=18)throw Error('negative');for(let p of split(a))st.push([p,d+1])}return{ok:true,cells,depth}}
for(let r of table){let z=shapes[r.shape],rho=P(r.scale),h=D(rho,q(8)),R=P(r.R),end=D(M(q(2),R),h),C=A(D(z.g0,rho),M(q(3,4),M(pow(rho,2),z.m2))),ct=M(h,z.cs[0]);if(!eq(C,P(r.C))||!eq(ct,P(r.contact)))throw Error('shape');if(!r.lam){if(cmp(ct,M(q(2),R))>=0n||cmp(ct,q(0))<=0n||z.H(z.cs[0])[0])throw Error('nonwin');out.push({shape:r.shape,scale:r.scale,R:r.R,nonwin:true});continue}let lam=P(r.lam),cert=[];for(let n=0;cmp(q(n),end)<0n;n++){let l=q(n),u=min(q(n+1),end),hb=Array.from({length:7},(_,k)=>D(sum(z.kn.map((v,i)=>{let t=q(i-z.J-3);return cmp(t,l)>0n?M(v,M(pow(S(t,l),6-k),pow(S(t,u),k))):q(0)})),q(720)));let d=[M(h,l),M(h,u)],a=d.map(x=>A(M(q(4),R),x)),b=d.map(x=>S(M(q(2),R),x)),wb=prod(prod(prod(d,a),b),b);wb=prod(prod(wb,[q(1),q(1)]),[q(1),q(1)]);let p=hb.map((x,i)=>S(M(M(q(2),lam),x),D(wb[i],q(16)))),v=prove(p);cert.push(v);cells+=v.cells}if(JSON.stringify(cert)!==JSON.stringify(r.cert))throw Error('cells');out.push({shape:r.shape,scale:r.scale,R:r.R,cert})}
return{out,cells};
}

function alternateCounts(config,prior,table,rows,display){
let shapes={base:shape(roots,[]),extended:shape(roots,free)},i=0,counts={windows:0,ratioWins:0,ratioNonwins:0,tailWins:0,tailNonwins:0,nonemptyWins:0,conditionalWins:0,subPoisson:0,subPoissonFinite:0,subPoissonTDL:0,subBinomial:0},out=[];
const check=(x,m)=>{if(!x)throw Error(m)},eq=(x,y)=>x===null?y===null:y!==null&&cmp(x,P(y))===0n,minList=a=>a.length?a.reduce(min):null;
function lens(R,s){if(cmp(s,M(q(2),R))>=0n)return q(0);return A(S(pow(R,3),M(q(3,4),M(pow(R,2),s))),D(pow(s,3),q(16)))}
function stats(mu,F,N,k){let V=F===null?null:S(A(mu,F),pow(mu,2)),lower=F===null?(N?D(mu,q(N)):q(0)):max(q(0),max(S(mu,D(F,q(2))),D(pow(mu,2),A(mu,F)))),multi=F===null||!lower[0]?q(1):min(q(1),D(F,M(q(2),lower))),tails=k.map(j=>{let a=[q(1),D(mu,q(j))];if(N&&j>N)a.push(q(0));if(F!==null){a.push(D(F,q(j*(j-1))));if(cmp(q(j),mu)>0n)a.push(D(V,A(V,pow(S(q(j),mu),2))))}return a.reduce(min)});return {V,lower,multi,tails}}
function chkStat(a,b){check(eq(a.V,b.variance)&&eq(a.lower,b.nonemptyLower)&&eq(a.multi,b.conditionalMultiCap)&&a.tails.every((x,j)=>eq(x,b.tails[j].cap)),'stats')}
for(let x of config.rows){let old=x.id?prior.rows.find(y=>y.id===x.id):prior.tdl.find(y=>y.rs===x.rs),z=shapes[x.shape],rho=P(x.scale),h=D(rho,q(8)),C=A(D(z.g0,rho),M(q(3,4),M(pow(rho,2),z.m2))),B=M(q(2),S(C,P(x.c))),Nsite=x.id?+x.id.split("_")[1]:null,geo=x.id?.split("/")[1].split("_")[0],p6=Nsite?M(M(q(Nsite*Nsite),pow(pi[0],2)),geo==='sc'?q(16,9):geo==='bcc'?q(3):q(32,9)):null;
for(let R0 of config.radii){let r=rows[i],d=display[i++],R=P(R0),mu=pow(R,3),end=M(q(2),R),t=table.find(y=>y.shape===x.shape&&y.scale===x.scale&&y.R===R0);check(r.id===(x.id||null)&&r.rs===x.rs&&r.R===R0&&eq(B,r.B)&&eq(mu,r.mu),'row');check(!Nsite||cmp(p6,pow(M(q(4),R),6))>0n,'injective');let oldr=old.real.map(y=>[P(y.b),P(y.cap)]);if(x.id==="HEG3D/bcc_27_P_27_0_30")oldr.push([q(1,10),P("56597862299/1000000000000")]);let cuts=oldr.map(y=>y[0]).filter(b=>cmp(b,end)<0n);cuts.push(end);cuts.sort((a,b)=>cmp(a,b)<0n?-1:cmp(a,b)>0n?1:0);cuts=cuts.filter((x,j)=>!j||cmp(x,cuts[j-1])!==0n);
function cap(b){let a=oldr.filter(y=>cmp(y[0],b)>=0n).map(y=>y[1]);if(Nsite)a.push(q(Nsite-1));let d=D(b,h);if(cmp(d,z.cs[0])<0n)a.push(D(M(B,b),M(q(2),z.H(d))));return minList(a)}
let layer=q(0),last=q(0),stop=0;for(let b of cuts){let u=cap(b),w=S(lens(R,last),lens(R,b)),c=r.oldcuts[stop++];check(eq(b,c.b)&&eq(u,c.cap)&&eq(w,c.weight),'old cut');if(u===null){layer=null;break}layer=A(layer,M(w,u));last=b}check(stop===r.oldcuts.length,'cuts');let e=cap(end),legacy=e===null?null:M(mu,e),oldF=minList([layer,legacy].filter(x=>x!==null)),F=t.lam?M(B,P(t.lam)):null,best=minList([oldF,F].filter(x=>x!==null));check(eq(legacy,r.legacy)&&eq(oldF,r.oldF)&&eq(F,r.ratioF)&&eq(best,r.best.F),'F');
let a=stats(mu,oldF,Nsite,config.thresholds),b=stats(mu,best,Nsite,config.thresholds);chkStat(a,r.old);chkStat(b,r.best);let rw=F!==null&&(oldF===null||cmp(F,oldF)<0n),tw=b.tails.map((v,k)=>cmp(v,a.tails[k])<0n),nw=cmp(b.lower,a.lower)>0n,cw=cmp(b.multi,a.multi)<0n;check(rw===r.ratioStrict&&JSON.stringify(tw)===JSON.stringify(r.tailWins)&&nw===r.nonemptyWin&&cw===r.conditionalWin,'comparison');counts.windows++;counts[rw?'ratioWins':'ratioNonwins']++;for(let v of tw)counts[v?'tailWins':'tailNonwins']++;if(nw)counts.nonemptyWins++;if(cw)counts.conditionalWins++;
let poisson=b.V!==null&&cmp(b.V,mu)<0n,bin=Nsite?M(mu,S(q(1),D(mu,q(Nsite)))):null,binwin=Nsite&&b.V!==null?cmp(b.V,bin)<0n:null;check(poisson===d.poisson&&binwin===d.binomial,'variance');if(poisson){counts.subPoisson++;counts[Nsite?'subPoissonFinite':'subPoissonTDL']++}if(binwin)counts.subBinomial++;
for(let j of r.joint){let Q=P(j.Q),aw=S(q(1),D(M(pow(M(Q,rho),2),z.L),q(2)));check(aw[0]>0n&&eq(M(P(t.lam),aw),j.coefficient)&&eq(F,j.RHS),'joint')}
out.push({id:r.id,rs:r.rs,R:r.R,ratioWin:rw,poisson,binomial:binwin,tailWins:tw})
}}
return{counts,out};
}
