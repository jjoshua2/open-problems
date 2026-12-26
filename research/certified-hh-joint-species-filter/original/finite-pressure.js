function finitePressure(prior){
const B=10n**48n,O=10n**12n,A=(x,m)=>{if(!x)throw Error(m)},F=(n,d)=>{A(d>0n,'den');return n>=0n?n/d:-((-n+d-1n)/d)},C=(n,d)=>-F(-n,d),ml=(a,b)=>F(a*b,B),mu=(a,b)=>C(a*b,B),dl=(a,b)=>F(a*B,b),du=(a,b)=>C(a*B,b),mn=(a,b)=>a<b?a:b,mx=(a,b)=>a>b?a:b;
function fx(x,up=false){let [a,b='1']=String(x).split('/');return (up?C:F)(BigInt(a)*B,BigInt(b))}
function ex(x){if(x<0n){let [l,u]=ex(-x);return[dl(B,u),du(B,l)]}let j=0,a=x,b=x;while(b>B){a=F(a,2n);b=C(b,2n);j++}let l=B,u=B,tl=B,tu=B;for(let k=1n;k<=60n;k++){tl=F(tl*a,B*k);tu=C(tu*b,B*k);l+=tl;u+=tu}u+=2n*C(tu*b,B*61n);while(j--){l=ml(l,l);u=mu(u,u)}return[l,u]}
function log1(x){A(x>=B&&x<=2n*B,'log domain');let a=dl(x-B,x+B),b=du(x-B,x+B),aa=ml(a,a),bb=mu(b,b),l=0n,u=0n,tl=a,tu=b;for(let k=1n;k<=111n;k+=2n){l+=F(tl,k);u+=C(tu,k);tl=ml(tl,aa);tu=mu(tu,bb)}return[2n*l,2n*(u+du(tu,113n*(B-bb)))]}const L2=log1(2n*B);
function log(x){A(x>0n,'log positive');let l=x,u=x,k=0n;while(u>2n*B){l=F(l,2n);u=C(u,2n);k++}while(l<B){l*=2n;u*=2n;k--}A(u<=2n*B,'scale');return[log1(l)[0]+k*(k>=0n?L2[0]:L2[1]),log1(u)[1]+k*(k>=0n?L2[1]:L2[0])]}
function atan(q){let l=0n,u=0n;for(let k=0n;k<100n;k++){let d=(2n*k+1n)*q**(2n*k+1n),a=F(B,d),b=C(B,d);if(k%2n){l-=b;u-=a}else{l+=a;u+=b}}u+=C(B,201n*q**201n);return[l,u]}
let a=atan(5n),b=atan(239n),pi=[16n*a[0]-4n*b[1],16n*a[1]-4n*b[0]];
function cos(x){let xx=[ml(x,x),mu(x,x)],l=B,u=B,tl=B,tu=B;for(let j=1n;j<=36n;j++){let d=B*(2n*j)*(2n*j-1n);tl=F(tl*xx[0],d);tu=C(tu*xx[1],d);if(j%2n){l-=tu;u-=tl}else{l+=tl;u+=tu}}l-=C(tu*xx[1],B*73n*74n);return[l,u]}
let cs=[];for(let j=0;j<16;j++){let l=F(pi[0]*BigInt(2*j+1),32n),u=C(pi[1]*BigInt(2*j+1),32n);let c=[cos(u)[0],cos(l)[1]];cs.push(c,c)}A(cs.length===32,'modes');
const choose=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x},N=32;
let out=[];for(let r of prior.filter(x=>x.L===32)){const T=fx(r.T),g=fx(r.g),w=fx(r.w),U=fx(r.U);A(g*g%B===0n,'g exact');let E=dl(ml(g,g),w);A(E===du(mu(g,g),w),'LF exact');let u=U-2n*E,qU=ex(-dl(w,T))[1],ph=ml(T,log(B-qU)[0]);let coef=Array(N+1).fill(0n);coef[0]=B;for(let c of cs){let wt=ex(du(2n*c[1],T))[1];for(let m=N;m>0;m--)coef[m]+=mu(coef[m-1],wt)}
let Z=0n;for(let d=0;d<=N/2;d++){let G=choose(2*d,d)*choose(N-2*d,N/2-d),w=ex(du(-u*BigInt(d),T))[1];Z+=G*mu(coef[2*d],w)}
let pres=ph-E-C(mu(T,log(Z)[1]),BigInt(N)),Utrial=fx(r.upper,true),k=mx(0n,pres-Utrial);let gc=0n;for(let c of cs){let wt=ex(du(2n*c[1]-F(u,2n),T))[1];gc+=log(B+wt)[1]}let co=ph-E-mu(T,L2[1])-C(mu(T,gc),BigInt(N));let old=mx(0n,co-Utrial);out.push({id:"HubbardHolstein/chain_32_A_e32_U0.025_w0.5_g0.353553",N,T:r.T,Ep:String(E),u:String(u),ZpresElectronUpper:String(Z),FpresLower:String(F(pres*O,B)),oldGrandLower:String(F(co*O,B)),upper:r.upper,kCrossLower:String(F(k*O,B)),oldGrandCross:String(F(old*O,B)),positive:k>0n,strict:k>old,D_lower:r.D_lower,D_upper:r.D_upper})}
return out}

if(typeof require!=='undefined'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(finitePressure(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2))}
