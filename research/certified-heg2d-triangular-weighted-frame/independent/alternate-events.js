function audit(F){
let sel=JSON.parse(F['selection.json']),W=JSON.parse(F['weight-rows.json']),sh=JSON.parse(F['shape-inputs.json']),expected=JSON.parse(F['rows.json']),assert=(x,s)=>{if(!x)throw Error(s)};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return[a/g,b/g]},p=x=>{x=String(x);if(x.includes('/'))return r(...x.split('/'));let [a,b='']=x.split('.');return r(BigInt(a+b),10n**BigInt(b.length))},ad=([a,b],[c,d])=>r(a*d+b*c,b*d),su=(x,[a,b])=>ad(x,[-a,b]),mu=([a,b],[c,d])=>r(a*c,b*d),di=([a,b],[c,d])=>r(a*d,b*c),sq=x=>mu(x,x),lt=([a,b],[c,d])=>a*d<b*c,min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a,z=r(0),one=r(1),two=r(2),ceil=(x,d=12)=>{let s=10n**BigInt(d),a=x[0]*s,b=x[1];return r(a/b+(a%b>0n?1n:0n),s)},down=(x,d=18)=>r(x[0]*10n**BigInt(d)/x[1],10n**BigInt(d)),str=x=>x.join('/'),sqrt=x=>{let s=10n**35n,v=x[0]*s*s/x[1],lo=0n,hi=1n<<BigInt(Math.ceil(v.toString(2).length/2)+1);while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m<=v)lo=m;else hi=m}return r(lo,s)},ulp=r(1,10n**35n);
function bis(test,lo=z,hi=one){assert(!test(lo),'low');if(!test(hi))return hi;for(let k=0;k<76;k++){let x=di(ad(lo,hi),two);if(test(x))hi=x;else lo=x}return hi}
const weights=W.weights.map((w,i)=>({C:p(sh[i].shape.C),m:w.modes.map(v=>({P:r(v.k2[0],4n*10n**90n),k2hi:r(v.k2[1],10n**90n),charge:r(3n*BigInt(v.w[0]),10n**90n)}))})),pi=r(W.pi[0],10n**90n);
function cosine(t){if(lt(sq(pi),t))return r(-1);let term=one,sum=one;for(let j=1;j<=17;j++){term=di(mu(term,t),r((2*j-1)*2*j));sum=j%2?su(sum,term):ad(sum,term)}return max(r(-1),sum)}
let out=[];
for(let a of sel.anchors){let n=Number(a.id.split('_')[1]),l=r(1,n),U=p(a.U),K=p(a.K),rs=p(a.rs),cap=[];
for(let h=1;h<=4;h++){let hi=one;for(let w of weights){let v=w.m[h-1],B=ad(w.C,U);hi=min(hi,bis(q=>q[0]===q[1]||lt(B,ad(di(max(K,di(mu(v.P,sq(su(q,l))),mu(q,su(one,q)))),rs),mu(v.charge,q))),l,one))}cap.push(ceil(hi,18))}
let old=expected.find(x=>x.id===a.id);assert(cap.map(x=>str(ceil(x))).join()===old.caps.join(),'caps');
let alias=[1,2].map(h=>str(ceil(di(ad(one,ad(sqrt(cap[2*h-1]),ulp)),two))));assert(alias.join()===old.alias.map(x=>x.aliasBound).join(),'alias');
function kin(p0,v,q0,qcap){let m=mu(p0,q0),h=mu(p0,sq(q0));if(!lt(l,m))return z;let den,offset;if(lt(qcap,q0)){
 if(!lt(p0,one))return null;
 let j=su(one,p0),a=di(mu(two,su(m,l)),j),root=di(ad(su(mu(two,h),l),mu(a,m)),ad(one,a)),x=max(m,min(qcap,root));den=su(su(x,h),di(sq(su(x,m)),j));offset=su(x,l);
 }else{den=su(qcap,h);offset=su(m,l)}
 if(!lt(z,den))return null;return di(mu(v.P,sq(offset)),den)
}
function event(hs,qs){let bounds=[];let best=one;for(let i=0;i<hs.length;i++){let h=hs[i],q0=qs[i],qcap=cap[h-1],mark=q0[0]?min(one,di(qcap,q0)):one,up=mark;if(q0[0])for(let w of weights){let v=w.m[h-1],B=ad(w.C,U);up=min(up,bis(x=>{let k=kin(x,v,q0,qcap);return k===null||lt(B,ad(di(max(K,k),rs),mu(v.charge,mu(x,q0))))},z,mark))}best=min(best,up);bounds.push(str(ceil(up)))}
let joint=best;for(let w of weights){let B=ad(w.C,U),charge=hs.reduce((s,h,i)=>ad(s,mu(w.m[h-1].charge,qs[i])),z);joint=min(joint,bis(x=>{let k=K;for(let i=0;i<hs.length;i++){if(!qs[i][0])continue;let f=kin(x,w.m[hs[i]-1],qs[i],cap[hs[i]-1]);if(f===null)return true;k=max(k,f)}return lt(B,ad(di(k,rs),mu(x,charge)))},z,best))}return {bounds,joint:str(ceil(joint))}}
let events=[];
for(let e of old.events){let d=p(e.delta),eta=p(e.eta),gamma=p(e.gamma),frac=mu(eta,max(gamma,di(ad(one,sqrt(su(mu(two,gamma),one))),two)));
let qs=[1,2,3,4].map(h=>{let v=weights[0].m[h-1],amp=su(mu(frac,cosine(di(mu(v.k2hi,sq(d)),two))),su(one,frac));return down(sq(max(z,amp)))});
let ps=[1,3].map(h=>{let v=weights[0].m[h-1],ideal=sqrt(di(su(mu(r(4),gamma),one),r(3))),err=di(mu(mu(v.k2hi,sq(d)),ad(sqrt(r(3,8)),ulp)),two),amp=su(mu(eta,su(ad(one,ideal),err)),one);return down(sq(max(z,amp)))});
let direct=event([1,2,3,4],qs),odd=event([1,3],ps);
assert(direct.joint===e.old&&odd.joint===e.star&&direct.bounds.join()===e.oldSep.map(x=>x.bound).join()&&odd.bounds.join()===e.starSep.map(x=>x.bound).join(),'event '+a.id+' '+e.delta+' '+e.eta+' '+e.gamma);
events.push({delta:e.delta,eta:e.eta,gamma:e.gamma,old:direct.joint,star:odd.joint,strict:lt(p(odd.joint),p(direct.joint)),rescue:direct.joint==='1/1'&&odd.joint!=='1/1',direct:direct.bounds,odd:odd.bounds})
}
out.push({id:a.id,caps:cap.map(x=>str(ceil(x))),alias,events})
}
return out
}