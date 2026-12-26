function certify(rows){
const B=10n**48n,O=10n**12n,A=(x,m)=>{if(!x)throw Error(m)},F=(n,d)=>{A(d>0n,'den');return n>=0n?n/d:-((-n+d-1n)/d)},C=(n,d)=>-F(-n,d),ml=(a,b)=>F(a*b,B),mu=(a,b)=>C(a*b,B),dl=(a,b)=>F(a*B,b),du=(a,b)=>C(a*B,b),mx=(a,b)=>a>b?a:b,mn=(a,b)=>a<b?a:b;
function fx(x,up=false){let [a,b='1']=String(x).split('/');return (up?C:F)(BigInt(a)*B,BigInt(b))}
function sqrtU(x){let n=x*B,l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let m=(h+l)>>1n;if(m*m<=n)l=m;else h=m}return l*l===n?l:l+1n}
function ex(x){if(x<0n){let [l,u]=ex(-x);return[dl(B,u),du(B,l)]}let j=0,a=x,b=x;while(b>B){a=F(a,2n);b=C(b,2n);j++}let l=B,u=B,tl=B,tu=B;for(let k=1n;k<=60n;k++){tl=F(tl*a,B*k);tu=C(tu*b,B*k);l+=tl;u+=tu}u+=2n*C(tu*b,B*61n);while(j--){l=ml(l,l);u=mu(u,u)}return[l,u]}
function log1(x){A(x>=B&&x<=2n*B,'log domain');let a=dl(x-B,x+B),b=du(x-B,x+B),aa=ml(a,a),bb=mu(b,b),l=0n,u=0n,tl=a,tu=b;for(let k=1n;k<=111n;k+=2n){l+=F(tl,k);u+=C(tu,k);tl=ml(tl,aa);tu=mu(tu,bb)}return[2n*l,2n*(u+du(tu,113n*(B-bb)))]}const L2=log1(2n*B);
function log(x){A(x>=B,'positive log');let l=x,u=x,k=0n;while(u>2n*B){l=F(l,2n);u=C(u,2n);k++}return[log1(l)[0]+k*L2[0],log1(u)[1]+k*L2[1]]}
function rootUpper(rhs){let l=0n,u=O;function test(j){let x=j*B/O;if(x===B)return true;const a=F(log(dl(B+x,B-x))[0],2n);return ml(x,a)>rhs}while(u-l>1n){let m=(l+u)>>1n;if(test(m))u=m;else l=m}A(test(u),'upper bisection');return u*B/O}
const lo=x=>String(F(x*O,B)),hi=x=>String(C(x*O,B));
let out=[];for(const r of rows){let N=r.d===1?32:64,z=2*r.d,h=sqrtU(BigInt(z)*B),V=BigInt(r.V),T=fx(r.T),K=fx(r.K[0]),KU=fx(r.K[1],true),bond=fx(r.neg[0]),bondU=fx(r.neg[1],true),fallback=0n;
if(T>0n){ // x=beta² z N²/[8(N-1)(1+beta Hmax)] = z N²/[8(N-1) T (T+Hmax)]
let Hmax=BigInt(z*N)*(V+2n)*B/4n,x=dl(BigInt(z*N*N)*B,8n*BigInt(N-1)*mu(T,T+Hmax));
fallback=F(ml(T,dl(2n*x,2n*B+x)),BigInt(N)); // log(1+x)>=2x/(2+x)
}
let oldL=mx(bond,dl(K,h)),newK=mx(K,fallback),lower=mx(bond,dl(newK,h)),weighted=ml(lower,lower),upper=B/2n,oldUpper=upper,root=upper,tanh=upper;
if(T>0n){let x=du(h,T),exp=ex(-2n*x)[0];tanh=F(du(B-exp,B+exp),2n); // exact upper on N=d/2, division safe below? use ceil
tanh=C(du(B-exp,B+exp),2n);
root=C(rootUpper(du(2n*KU,T)),2n);let ch=C(ex(x)[1]+ex(-x)[1],2n),sh=C(ex(x)[1]-ex(-x)[0],2n);oldUpper=mn(B/2n,mn(C(sh,2n),sqrtU(C(log(ch)[1],2n))));upper=mn(tanh,root);A(lower<=upper,'incompatible bounds')}
out.push({d:r.d,V:r.V,T:r.T,sites:N,K_prior:r.K,K_fallback:lo(fallback),K_lower:lo(newK),prior_bond_lower:r.neg[0],prior_bond_upper:r.neg[1],N_site_priorK_lower:lo(oldL),N_site_lower:lo(lower),N_site_upper:hi(upper),N_site_tanh_upper:hi(tanh),N_site_root_upper:hi(root),N_site_old_word_Pinsker_upper:hi(oldUpper),weighted_two_copy_lower:lo(weighted),normalized_two_copy_lower:T>0n?lo(2n*weighted):null,success:T>0n?"1/2":null,site_vs_bond_lower_strict:lower>bond,site_vs_bond_upper_strict:lower>bondU,kinetic_rescue:K===0n&&newK>0n,fallback_improvement:newK>K,upper_strict:BigInt(hi(upper))<BigInt(hi(oldUpper)),root_strict:BigInt(hi(root))<BigInt(hi(tanh))})}
let contrasts=[];for(let d of [1,2])for(let V of [1,2,4]){let rr=out.filter(r=>r.d===d&&r.V===V&&r.T!=='0');for(let i=0;i<rr.length;i++)for(let j=i+1;j<rr.length;j++){let a=rr[i],b=rr[j],gap=BigInt(a.N_site_lower)-BigInt(b.N_site_upper),old=BigInt(a.N_site_priorK_lower)-BigInt(b.N_site_old_word_Pinsker_upper);contrasts.push({d,V,low:a.T,high:b.T,gap:String(gap),oldGap:String(old),strict:gap>0n,oldStrict:old>0n})}}
const p=out.filter(x=>x.T!=='0');return{rows:out,contrasts,counts:{positive:p.filter(x=>BigInt(x.N_site_lower)>0n).length,site_vs_bond_lower:p.filter(x=>x.site_vs_bond_lower_strict).length,site_vs_bond_upper:p.filter(x=>x.site_vs_bond_upper_strict).length,kinetic_rescue:p.filter(x=>x.kinetic_rescue).length,fallback_improvement:p.filter(x=>x.fallback_improvement).length,upper_strict:p.filter(x=>x.upper_strict).length,root_strict:p.filter(x=>x.root_strict).length,contrasts:contrasts.filter(x=>x.strict).length,old:contrasts.filter(x=>x.oldStrict).length,new:contrasts.filter(x=>x.strict&&!x.oldStrict).length}}}

if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(certify(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2))}
