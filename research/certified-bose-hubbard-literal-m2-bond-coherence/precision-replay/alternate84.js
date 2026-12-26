function m2Bound(anchor){
const B=10n**84n,O=10n**12n,A=(x,m)=>{if(!x)throw Error(m)},F=(n,d)=>{A(d>0n,'den');return n>=0n?n/d:-((-n+d-1n)/d)},C=(n,d)=>-F(-n,d),ml=(a,b)=>F(a*b,B),mu=(a,b)=>C(a*b,B),dl=(a,b)=>F(a*B,b),du=(a,b)=>C(a*B,b),mx=(a,b)=>a>b?a:b,mn=(a,b)=>a<b?a:b;
function fx(x,up=false){let [a,b='1']=String(x).split('/');return (up?C:F)(BigInt(a)*B,BigInt(b))}
function ex(x){if(x<0n){let [l,u]=ex(-x);return[dl(B,u),du(B,l)]}let j=0,a=x,b=x;while(b>B){a=F(a,2n);b=C(b,2n);j++}let l=B,u=B,tl=B,tu=B;for(let k=1n;k<=60n;k++){tl=F(tl*a,B*k);tu=C(tu*b,B*k);l+=tl;u+=tu}u+=2n*C(tu*b,B*61n);while(j--){l=ml(l,l);u=mu(u,u)}return[l,u]}
function log1(x){A(x>=B&&x<=2n*B,'log domain');let a=dl(x-B,x+B),b=du(x-B,x+B),aa=ml(a,a),bb=mu(b,b),l=0n,u=0n,tl=a,tu=b;for(let k=1n;k<=111n;k+=2n){l+=F(tl,k);u+=C(tu,k);tl=ml(tl,aa);tu=mu(tu,bb)}return[2n*l,2n*(u+du(tu,113n*(B-bb)))]}const L2=log1(2n*B);
function log(x){A(x>=B,'positive log');let l=x,u=x,k=0n;while(u>2n*B){l=F(l,2n);u=C(u,2n);k++}return[log1(l)[0]+k*L2[0],log1(u)[1]+k*L2[1]]}

const N=anchor.N,ux=String(anchor.U).split('.'),U=fx(ux.length===2?ux.join('')+'/'+String(10**ux[1].length):ux[0]),Up=fx(anchor.ratio,true);
if(ex(200n*B)[0]<B*B)throw Error("tail cutoff");
const sqrtUpper=(n)=>{let l=0n,h=2n*B;while(h-l>1n){let m=(l+h)/2n;if(m*m>=n)h=m;else l=m}return h},sq2=sqrtUpper(2n*B*B);const eu=x=>x>=200n*B?1n:ex(-x)[1],sc=x=>String(F(x*O,B)),su=x=>String(C(x*O,B));
let cs=[];for(let k of [12,13,14,15,16,18,20,22,24,26,28,30]){let c=B*BigInt(k)/4n,alpha=U-12n*B-c,beta=U-du(48n*B,c);if(alpha>=0n&&beta>=0n)cs.push({k,alpha,beta})}
if(!cs.length)return {id:anchor.id,status:"nonnegative Young cone infeasible",controls:cs.length,rows:[]};
let dim=1n;for(let k=1;k<=N;k++)dim=dim*BigInt(N-1+k)/BigInt(k);let logdim=log(dim*B)[1];let rows=[];for(let t of ["1/20","1/10","1/4","1/2","3/4","1","5/4","3/2","7/4","2","5/2","3"]){let T=fx(t),best=null;for(let c of cs){let a=F(c.alpha,2n),zz=B+eu(dl(a,T));for(let m=1;m<N;m++){let e=a*BigInt(m)+c.beta*BigInt(m*(m-1)/2);zz+=eu(dl(e,T))}let fl=-mu(T,log(zz)[1]);if(best===null||fl>best.fl)best={...c,fl,zz}}
 let fl=best.fl,prod=fl,canon=null; // Canonical exact finite coefficient on primary and matched <=100 heldouts only
 if(N<=100){let w=Array.from({length:N},(_,m)=>eu(dl(best.beta*BigInt(m*(m-1)/2),T))),bin=[1n],v=[B],Z=0n,checks=0;for(let p=1;p<N;p++)bin.push(bin[p-1]*BigInt(N-p+1)/BigInt(p));
 for(let occ=1;occ<=N;occ++){let p=N-occ,next=Array(p+1).fill(0n);for(let m=0;m<=p;m++)for(let y=0;y<=m;y++)if(m-y<v.length){next[m]+=mu(v[m-y],w[y]);checks++}Z+=bin[p]*mu(next[p],eu(dl(best.alpha*BigInt(p),T)));v=next}
 let l=-C(mu(T,log(Z)[1]),BigInt(N));canon={Z:String(Z),fl:sc(l),checks};if(l>fl)fl=l}
 let k=mx(0n,fl-Up),kprod=mx(0n,prod-Up),base=mx(0n,-C(mu(T,logdim),BigInt(N))-Up);let sqrt2Upper=sq2; // scale10^48 exact directed sqrt2
 if(sqrt2Upper*sqrt2Upper<2n*B*B)throw Error("sqrt");let coh=F(k*B,8n*sqrt2Upper),prob=ml(coh,coh);rows.push({T:t,c:String(best.k)+"/4",alpha:sc(best.alpha),beta:sc(best.beta),prodZ:String(best.zz),prodLower:sc(prod),canon,Fno2Lower:sc(fl),k2:sc(k),coherence:sc(coh),joint02:sc(prob),entropyK2:sc(base),productK2:sc(kprod),strict:k>base,positive:k>0n,canonStrict:k>kprod})}
 let g=-Up,coh=F(g*B,8n*sq2);return{id:anchor.id,status:"qualified",dim:String(dim),ground:{k2:sc(g),coherence:sc(coh),joint02:sc(ml(coh,coh))},rows}
}
function compareRefinement(input,old,peer){let a=input.map(m2Bound),im=[],dif=[];for(let r of a){let p=peer.out.find(x=>x.id===r.id),o=old.find(x=>x.id===r.id);if(!r.rows.length)continue;for(let x of r.rows){let y=p.rows.find(z=>z.T===x.T),z=o.rows.find(z=>z.T===x.T);for(let k of ["k2","coherence","joint02","Fno2Lower","entropyK2","prodLower","productK2"]){if(BigInt(x[k])<BigInt(y[k])||BigInt(x[k])<BigInt(z[k]))throw Error("loss");if(x[k]!==y[k])dif.push([r.id,x.T,k])}if(x.canon&&BigInt(x.canon.fl)<BigInt(y.canon))throw Error("canonical loss");if(BigInt(y.k2)>BigInt(z.k2))im.push([r.id,x.T,z.k2,y.k2]);}}if(dif.length||im.length!==9)throw Error("refinement comparison");return {a,im};} 
if(typeof require==="function"&&typeof module==="object"&&require.main===module){let fs=require("fs");if(process.argv.length!==5)throw Error("usage node alternate84.js input.json original-expected.json peer-refined.json");let [i,o,p]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,"utf8")));console.log(JSON.stringify(compareRefinement(i,o.rows,p.refined)));}
