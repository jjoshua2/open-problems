
const A=(x,m)=>{if(!x)throw Error(m)},B=10n**72n,O=10n**12n,F=(n,d)=>{A(d>0n,'den');return n>=0n?n/d:-((-n+d-1n)/d)},C=(n,d)=>-F(-n,d),min=(xs)=>xs.reduce((a,b)=>a<b?a:b),max=(xs)=>xs.reduce((a,b)=>a>b?a:b);
const I=(n,d=1n)=>[F(BigInt(n)*B,BigInt(d)),C(BigInt(n)*B,BigInt(d))];
function parse(s){s=String(s);if(s.includes('/'))return I(...s.split('/'));let sign=s.startsWith('-')?-1n:1n;s=s.replace(/^[-+]/,'');let [i,f='']=s.split('.');return I(sign*BigInt((i||'0')+f),10n**BigInt(f.length))}
const Z=I(0),ONE=I(1),TWO=I(2),HALF=I(1,2),QUART=I(1,4);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return[F(min(p),B),C(max(p),B)]},div=(a,b)=>{A(b[0]>0n,'div positive');let l=a.flatMap(x=>b.map(y=>F(x*B,y))),u=a.flatMap(x=>b.map(y=>C(x*B,y)));return[min(l),max(u)]},sc=(a,n,d=1)=>mul(a,I(n,d)),sum=a=>a.reduce(add,Z),cap=(a,b)=>[min([a[0],b[0]]),min([a[1],b[1]])],mx=(a,b)=>[max([a[0],b[0]]),max([a[1],b[1]])];
function sq(a){if(a[0]>=0n)return mul(a,a);if(a[1]<=0n)return mul(neg(a),neg(a));return[0n,C(max(a.map(x=>x*x)),B)]}
function sqrtI(n){let v=BigInt(n)*B*B,l=0n,h=1n;while(h*h<=v)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m*m<=v)l=m;else h=m}return l*l===v?[l,l]:[l,h]}
const sqrt2=sqrtI(2);
function expEndpoint(x){if(x<0n)return div(ONE,expEndpoint(-x));let a=[x,x],k=0;while(a[1]>B/8n){a=div(a,TWO);k++}let term=ONE,s=ONE;for(let j=1;j<=48;j++){term=div(mul(term,a),I(j));s=add(s,term)}
 let next=div(mul(term,a),I(49)),ratio=div(a,I(50)),tail=div(next,sub(ONE,ratio));s[1]+=tail[1];while(k--)s=sq(s);return s}
function ex(a){return[expEndpoint(a[0])[0],expEndpoint(a[1])[1]]}
function lnNear(a){A(a[0]>=B&&a[1]<=2n*B,'ln near');let t=div(sub(a,ONE),add(a,ONE)),t2=sq(t),term=t,s=Z;for(let k=1;k<=181;k+=2){s=add(s,div(term,I(k)));term=mul(term,t2)}s[1]+=div(term,sc(sub(ONE,t2),183))[1];return sc(s,2)}
const LN2=lnNear(TWO);
function logEndpoint(x){A(x>0n,'positive ln');let k=0,a=[x,x];while(a[1]>2n*B){a=div(a,TWO);k++}while(a[0]<B){a=sc(a,2);k--}A(a[1]<=2n*B,'scale ln');return add(lnNear(a),sc(LN2,k))}
function ln(a){return[logEndpoint(a[0])[0],logEndpoint(a[1])[1]]}
function atanInv(q){let a=I(1,q),a2=sq(a),term=a,sum0=Z;for(let k=0;k<135;k++){let t=div(term,I(2*k+1));sum0=k%2?sub(sum0,t):add(sum0,t);term=mul(term,a2)}sum0[0]-=div(term,I(271))[1];return sum0}
const PI=sub(sc(atanInv(5),16),sc(atanInv(239),4));
function cos(a){let a2=sq(a),term=ONE,r=ONE;for(let k=1;k<=42;k++){term=div(mul(term,a2),I(2*k*(2*k-1)));r=k%2?sub(r,term):add(r,term)}r[0]-=div(mul(term,a2),I(85*86))[1];return r}
const lo=x=>String(F(x[0]*O,B)),hi=x=>String(C(x[1]*O,B)),choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a};
function finiteAlt(prior){
 let modes=[];for(let j=0;j<16;j++)modes.push(cos(sc(PI,2*j+1,32)));let out=[];
 for(let p of prior.filter(x=>x.L===32)){let T=parse(p.T),Ep=div(sq(parse(p.g)),parse(p.w)),u=sub(parse(p.U),sc(Ep,2)),ph=mul(T,ln(sub(ONE,ex(neg(div(parse(p.w),T))))));
 let coeff=[ONE];for(let c of modes){let z=ex(div(sc(c,2),T)),z2=sq(z),next=Array.from({length:coeff.length+2},()=>Z);for(let m=0;m<coeff.length;m++){next[m]=add(next[m],coeff[m]);next[m+1]=add(next[m+1],sc(mul(coeff[m],z),2));next[m+2]=add(next[m+2],mul(coeff[m],z2))}coeff=next}
 let terms=[];for(let d=0;d<=16;d++){let G=choose(2*d,d)*choose(32-2*d,16-d);terms.push(sc(mul(coeff[2*d],ex(neg(div(sc(u,d),T)))),G))}
 let Zp=sum(terms),Fp=sub(sub(ph,Ep),sc(mul(T,ln(Zp)),1,32)),k=mx(Z,sub(Fp,parse(p.upper)));
 let gc=sum(modes.map(c=>sc(ln(add(ONE,ex(div(sub(sc(c,2),sc(u,1,2)),T)))),2))),co=sub(sub(sub(ph,Ep),mul(T,LN2)),sc(mul(T,gc),1,32)),old=mx(Z,sub(co,parse(p.upper)));
 out.push({T:p.T,Ep:Ep.map(String),u:u.map(String),Zp:Zp.map(String),FpresLower:lo(Fp),oldGrandLower:lo(co),kCrossLower:lo(k),oldGrandCross:lo(old)});
 }return out
}
function jointAlt(tdl,finite,prior){
 let out=[];
 for(let r of [...tdl.map(x=>({...x,finite:false,kCrossLower:x.crossL})),...finite.map(x=>({...x,finite:true}))]){
 let T=parse(r.T),U=r.finite?I(1,40):parse(r.id.match(/_U([^_]+)_/)[1]),k=I(r.kCrossLower,O),row=prior.find(x=>parse(x.T)[0]===T[0]&&parse(x.U)[0]===U[0]&&(r.finite?x.L===32:x.L==='TDL')),dL=row?parse(row.D_lower):Z,dU=row?parse(row.D_upper):HALF;
 let H=div(k,sc(sqrt2,2)),W=sc(sq(k),1,8),P=x=>sc(add(sq(x),sq(sub(HALF,x))),2),pL=dL[0]>QUART[1]?P(dL):dU[1]<QUART[0]?P(dU):QUART,pU=cap(mx(P(dL),P(dU)),sub(HALF,W));
 let x=div(sqrt2,T),E=ex(sc(x,2)),e=ex(neg(sc(x,2))),par=sc(div(sub(ONE,e),add(ONE,e)),1,2);
 let so=cap(HALF,sc(sub(E,e),1,8)),bo=cap(HALF,sc(sub(add(E,e),TWO),1,8)),ss=cap(par,so),bb=cap(par,bo);
 let wold=cap(I(3,8),add(sq(so),cap(sq(bo),sc(pU,1,2)))),wnew=cap(I(3,8),add(sq(ss),cap(sq(bb),sc(pU,1,2)))),nl=div(W,pU),nu=cap(I(3,2),div(wnew,pL)),no=cap(I(3,2),div(wold,pL));
 out.push({id:r.id,finite:r.finite,T:r.T,kCrossLower:r.kCrossLower,holeSumLower:lo(H),doubleSumLower:lo(H),targetedPairPerSpinLower:lo(sc(H,1,2)),weightedJointLower:lo(W),weightedJointUpper:hi(wnew),weightedOldWordUpper:hi(wold),normalizedJointLower:lo(nl),normalizedJointUpper:hi(nu),normalizedOldWordUpper:hi(no),successLower:lo(pL),successUpper:hi(pU),Dprior:row?{lower:row.D_lower,upper:row.D_upper}:null,singleFlipSumUpper:hi(ss),bothFlipSumUpper:hi(bb),paritySumUpper:hi(par),positive:W[0]>0n,upperStrict:BigInt(hi(wnew))<BigInt(hi(wold)),normStrict:BigInt(hi(nu))<BigInt(hi(no))});
 }return out
}

function contrastsAlt(rows){let out=[];for(let id of [...new Set(rows.map(x=>x.id))]){let rr=rows.filter(x=>x.id===id);for(let i=0;i<rr.length;i++)for(let j=i+1;j<rr.length;j++){let a=rr[i],b=rr[j];A(parse(a.T)[1]<parse(b.T)[0],'T strictly ordered '+id);let gap=(x,y)=>String(BigInt(x)-BigInt(y)),weightedGap=gap(a.weightedJointLower,b.weightedJointUpper),oldWeightedGap=gap(a.weightedJointLower,b.weightedOldWordUpper),normGap=gap(a.normalizedJointLower,b.normalizedJointUpper),oldNormGap=gap(a.normalizedJointLower,b.normalizedOldWordUpper);out.push({id,low:a.T,high:b.T,weightedGap,oldWeightedGap,normGap,oldNormGap,strict:BigInt(weightedGap)>0n,oldStrict:BigInt(oldWeightedGap)>0n,normStrict:BigInt(normGap)>0n,oldNormStrict:BigInt(oldNormGap)>0n})}}return out}

if(typeof require!=='undefined'&&require.main===module){let fs=require('fs');A(process.argv.length===5,'usage');let [tdl,finite,prior]=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')));let a=finiteAlt(prior),rows=jointAlt(tdl,finite,prior),contrasts=contrastsAlt(rows);console.log(JSON.stringify({finite:a,rows,contrasts},null,2))}
