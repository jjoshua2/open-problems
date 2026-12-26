
function alternate(wit,ang,oldB,oldM){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("den");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},parse=x=>{let s=String(x);if(s.includes("/"))return F(...s.split("/"));let [a,b=""]=s.split(".");return F(a+b,10n**BigInt(b.length))},add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>F(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,k)=>F(a[0]**BigInt(k),a[1]**BigInt(k)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join("/"),zero=F(0),one=F(1),Z=10n**105n;
let checks=0;const ck=(c,m)=>{checks++;if(!c)throw Error(m)},min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b;
function fl(a,b){let q=a/b;if(a<0n&&a%b)q--;return q} const ce=(a,b)=>-fl(-a,b);
function floorQ(a,scale=10n**15n){return F(fl(a[0]*scale,a[1]),scale)}function ceilQ(a,scale=10n**15n){return F(ce(a[0]*scale,a[1]),scale)}
const arc=(d,n)=>{let v=zero;for(let i=0;i<n;i++)v=add(v,F(i%2?-1:1,BigInt(2*i+1)*BigInt(d)**BigInt(2*i+1)));let w=add(v,F(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return [min(v,w),max(v,w)]};
let [a,b]=arc(5,160),[c,d]=arc(239,80),pi=[sub(mul(F(16),a),mul(F(4),d)),sub(mul(F(16),b),mul(F(4),c))];
function sqrtBounds(x){ck(x[0]>=0n,"sqrt");let lo=0n,hi=Z;while(hi*hi*x[1]<=x[0]*Z*Z)hi*=2n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m*x[1]<=x[0]*Z*Z)lo=m;else hi=m}return[F(lo,Z),F(hi,Z)]}
let fac=[1n];for(let i=1;i<=40;i++)fac.push(fac[i-1]*BigInt(i));
function coeffSquare(P){let c=Array(2*P.length-1).fill(zero);for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++)c[i+j]=add(c[i+j],mul(P[i],P[j]));return c}
function norm(P,beta){// collect rational even/odd coefficients before any interval roots
let A=zero,B=zero,C=coeffSquare(P);
for(let k=0;k<C.length;k++){let m=Math.floor(k/2);if(k%2===0)A=add(A,mul(C[k],div(F(fac[m],2),pow(beta,m+1))));else{let odd=fac[2*m+1]/(2n**BigInt(m)*fac[m]);B=add(B,mul(C[k],div(F(odd,2n**BigInt(m+2)),pow(beta,m+1))))}}
let s=[sqrtBounds(div(pi[0],beta))[0],sqrtBounds(div(pi[1],beta))[1]],u=add(A,mul(B,s[0])),v=add(A,mul(B,s[1]));return [min(u,v),max(u,v)]
}
const interval=(lo,hi)=>[lo,hi],iadd=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])],isub=(x,y)=>[sub(x[0],y[1]),sub(x[1],y[0])],iScale=(x,v)=>cmp(v,zero)>=0n?[mul(x[0],v),mul(x[1],v)]:[mul(x[1],v),mul(x[0],v)],imult=(x,y)=>{let z=x.flatMap(a=>y.map(b=>mul(a,b)));return[z.reduce(min),z.reduce(max)]},idiv=(x,y)=>{ck(cmp(y[0],zero)>0n,"positive norm");return imult(x,[div(one,y[1]),div(one,y[0])])},enclose=(x)=>[floorQ(x[0],Z),ceilQ(x[1],Z)];
const logScale=Z,iv=x=>[fl(x[0]*logScale,x[1]),ce(x[0]*logScale,x[1])],ad=(a,b)=>[a[0]+b[0],a[1]+b[1]],su=(a,b)=>[a[0]-b[1],a[1]-b[0]],mu=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y));return[fl(z.reduce((a,b)=>a<b?a:b),logScale),ce(z.reduce((a,b)=>a>b?a:b),logScale)]},di=(a,b)=>{ck(b[0]>0n,"log denominator");let z=a.flatMap(x=>b.map(y=>F(x*logScale,y)));return[fl(...z.reduce(min)),ce(...z.reduce(max))]};
function logUnit(x){ck(cmp(x,one)>=0n&&cmp(x,F(2))<=0n,"range");let y=iv(div(sub(x,one),add(x,one))),y2=mu(y,y),t=y,s=[0n,0n];for(let k=0;k<190;k++){s=ad(s,di(t,iv(F(2*k+1))));t=mu(t,y2)}let tail=di(di(t,iv(F(381))),su([logScale,logScale],y2));return[2n*s[0],2n*(s[1]+tail[1])]}
let ln2=logUnit(F(2));
function log(x){if(cmp(x,one)<0n){let y=log(div(one,x));return[F(-y[1][0],y[1][1]),F(-y[0][0],y[0][1])]}let k=0;while(cmp(x,F(2))>0n){x=div(x,F(2));k++}let t=logUnit(x);return[F(t[0]+BigInt(k)*ln2[0],logScale),F(t[1]+BigInt(k)*ln2[1],logScale)]}
function term(q,d){let x=add(q,d);ck(cmp(x,zero)>0n,"positive endpoint");return sub(mul(x,log(div(x,q))[0]),d)}
function deltaMin(P,Q){let d=isub(P,Q),sign=cmp(d[0],zero)>0n?1:cmp(d[1],zero)<0n?-1:0,v=sign===1?d[0]:sign===-1?neg(d[1]):zero;return{d,sign,v}}
function same(a,b,k){ck(str(a)===b,k)}
function compareRounded(alt,old,k){same(floorQ(alt[0]),old[0],k+" lo");same(ceilQ(alt[1]),old[1],k+" hi")}
function mkCoeffs(n){// recurrence for binomial effects, not direct alternating formula
let pol=[[1n]];for(let t=0;t<n;t++){let next=Array.from({length:t+2},()=>Array(t+2).fill(0n));for(let k=0;k<pol.length;k++)for(let i=0;i<pol[k].length;i++){let a=pol[k][i];next[k][i]+=a;next[k][i+1]-=a;next[k+1][i+1]+=a}pol=next}
for(let i=0;i<=n;i++)ck(pol.reduce((a,p)=>a+p[i],0n)===(i===0?1n:0n),"POVM polynomial sum");return pol
}
let witness=wit.at(-1).p.map(parse),prior=ang.rows.slice(-2),binary=[],multi=[];
for(let a of prior){
let w=parse(a.omega),P=cmp(w,one)===0n?[one,one]:witness,e=a.fidelityError?parse(a.fidelityError):zero,angN=parse(a.entropyNatsLower),Nm=norm(P,div(w,F(2)));
if(cmp(w,one)!==0n){let L=parse("1659772149994297/1000000000000000"),U=parse("829886074997151/500000000000000"),gap=sub(F(3,2),sub(U,w));ck(cmp(gap,zero)>0n&&cmp(pow(e,2),div(sub(U,L),gap))>=0n,"inherited fidelity upper")}
function moment(s,i,j,Q=P){// alternative completion square via beta=(w/2)+(a+b)/4-(a-b)^2/[4(2w+a+b)]
let a=mul(mul(F(i),s),w),b=mul(mul(F(j),s),w),alpha=mul(F(2),w),den=add(alpha,add(a,b)),beta=add(div(w,F(2)),sub(div(add(a,b),F(4)),div(pow(sub(a,b),2),mul(F(4),den)))),N=(Q===P?Nm:norm(Q,div(w,F(2))));return enclose(iScale(idiv(norm(Q,beta),N),div(alpha,den)))}
const err=x=>enclose([sub(x[0],e),add(x[1],e)]),contain=(x,v)=>cmp(x[0],v)<=0n&&cmp(x[1],v)>=0n;
for(let s0 of ["1/4","1/2","1","2","4"]){let s=parse(s0),mi=err(moment(s,1,0)),ti=err(moment(s,1,1)),old=oldB.rows.find(x=>x.id===a.id&&x.s===s0);
compareRounded(mi,old.m,"binary m");compareRounded(ti,old.t,"binary t");let cov=isub(ti,imult(mi,mi)),sign=cmp(cov[1],zero)<0n?-1:cmp(cov[0],zero)>0n?1:0;compareRounded(cov,old.cov,"binary cov");ck(sign===old.sign&&sign===-1,"binary sign");let c0=neg(cov[1]),d=neg(c0),Q11=pow(mi[1],2),Q00=pow(sub(one,mi[0]),2),v=cmp(mi[1],F(1,2))<0n?mi[1]:cmp(mi[0],F(1,2))>0n?mi[0]:F(1,2),Q01=mul(v,sub(one,v));
let rad=add(add(term(Q11,d),term(Q00,d)),mul(F(2),term(Q01,neg(d)))),pin=mul(F(8),pow(c0,2)),joint=add(angN,max(pin,rad));
same(floorQ(c0),old.c0,"binary c0");same(floorQ(rad),old.radialKL,"binary KL");same(floorQ(pin),old.radialPinsker,"binary Pin");same(floorQ(joint),old.jointNats,"binary total");same(floorQ(div(joint,F(ln2[1],logScale))),old.jointBits,"binary bits");ck(cmp(rad,pin)>0n&&cmp(joint,angN)>0n,"binary strict");
let freeM=div(one,add(one,s)),freeT=pow(freeM,2),Q=[one];ck(contain(moment(s,1,0,Q),freeM)&&contain(moment(s,1,1,Q),freeT),"free binary");
binary.push({id:a.id,s:s0,sign,radialKL:str(floorQ(rad)),pinsker:str(floorQ(pin)),joint:str(floorQ(joint)),bits:str(floorQ(div(joint,F(ln2[1],logScale))))})
}
let prob=parse(a.prob[0]),angCheck=add(mul(prob,log(mul(F(2),prob))[0]),mul(sub(one,prob),log(mul(F(2),sub(one,prob)))[0]));same(floorQ(angCheck),a.entropyNatsLower,"prior angular binary KL");let s=F(2),C=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>moment(s,i,j))),freeC=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>moment(s,i,j,[one])));
for(let i=0;i<=6;i++)for(let j=0;j<=6;j++)ck(contain(freeC[i][j],div(one,mul(add(one,mul(s,F(i))),add(one,mul(s,F(j)))))),"free unequal moment");
for(let n of [2,3,4,6]){
let old=oldM.rows.find(x=>x.id===a.id&&x.n===n),co=mkCoeffs(n),m=[],full=[],sum=[zero,zero];let fm=co.map(c=>c.reduce((a,v,i)=>add(a,div(F(v),add(one,mul(s,F(i))))),zero));ck(cmp(fm.reduce(add,zero),one)===0n&&fm.every(x=>cmp(x,zero)>0n),"free count mass");for(let k=0;k<=n;k++)for(let l=0;l<=n;l++){let f=zero;for(let i=0;i<=n;i++)for(let j=0;j<=n;j++)f=add(f,div(F(co[k][i]*co[l][j]),mul(add(one,mul(s,F(i))),add(one,mul(s,F(j))))));ck(cmp(f,mul(fm[k],fm[l]))===0n,"free full count independence");}
for(let k=0;k<=n;k++){let t=[zero,zero];for(let j=0;j<=n;j++)t=iadd(t,iScale(C[j][0],F(co[k][j])));m[k]=err(t)}
let rad=zero,l1=zero,signs={positive:0,negative:0,unknown:0},cells=[];
for(let k=0;k<=n;k++)for(let l=0;l<=n;l++){let t=[zero,zero];for(let i=0;i<=n;i++)for(let j=0;j<=n;j++)if(co[k][i]&&co[l][j])t=iadd(t,iScale(C[i][j],F(co[k][i]*co[l][j])));sum=iadd(sum,t);let P=err(t),Q=imult(m[k],m[l]),{d,sign,v}=deltaMin(P,Q),x=old.cells.find(z=>z.k===k&&z.l===l);
ck(cmp(P[0],zero)>0n&&cmp(P[1],one)<0n&&cmp(Q[0],zero)>0n&&cmp(Q[1],one)<0n,"positive true interval");compareRounded(P,x.P,"P");compareRounded(Q,x.Q,"Q");compareRounded(d,x.delta,"delta");ck(sign===x.sign&&sign!==0,"cell sign");let f=term(Q[1],mul(F(sign),v));same(floorQ(v),x.c0,"c0");same(floorQ(f),x.KL,"cell KL");rad=add(rad,f);l1=add(l1,v);signs[sign===1?"positive":sign===-1?"negative":"unknown"]++;cells.push({k,l,sign,c0:str(floorQ(v)),KL:str(floorQ(f))});
}
ck(contain(sum,one),"sum trial table");let pin=div(pow(l1,2),F(2)),total=add(angN,max(rad,pin)),base=parse(binary.find(x=>x.id===a.id&&x.s==="2").radialKL);
same(floorQ(rad),old.radialKL,"multi KL");same(floorQ(pin),old.radialPinsker,"multi Pin");same(floorQ(max(rad,pin)),old.radialBest,"multi best");same(floorQ(total),old.jointNats,"multi total");same(floorQ(div(total,F(ln2[1],logScale))),old.jointBits,"multi bits");ck(JSON.stringify(signs)===JSON.stringify(old.signs)&&cmp(rad,base)>0n&&old.strictOverBinary,"multi strict");
multi.push({id:a.id,n,radialKL:str(floorQ(rad)),radialPinsker:str(floorQ(pin)),jointNats:str(floorQ(total)),jointBits:str(floorQ(div(total,F(ln2[1],logScale)))),signs,cells})
}
}
return {checks,binary,multi}
}
