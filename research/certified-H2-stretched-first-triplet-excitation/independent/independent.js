// Independent H2 full spin/parity audit, no author checker execution.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('den');let d=gcd(a,b);return[a/d,b/d]},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],P=s=>q(...s.split('/')),pow=(x,n)=>q(x[0]**BigInt(n),x[1]**BigInt(n)),sum=a=>a.reduce(A,q(0));
function ck(x,m){if(!x)throw Error(m)}
const F=10n**60n,T=10n**12n,fl=(x,d)=>{let v=x[0]*d;return v/x[1]-(v<0n&&v%x[1]!==0n?1n:0n)},ce=(x,d)=>-fl(N(x),d),iv=x=>[q(fl(x,F),F),q(ce(x,F),F)],out=x=>[String(fl(x[0],T)),String(ce(x[1],T))];
const min=(a,b)=>C(a,b)<0n?a:b,max=(a,b)=>C(a,b)>0n?a:b,I=x=>[x,x], ia=(a,b)=>[A(a[0],b[0]),A(a[1],b[1])],is=(a,b)=>[S(a[0],b[1]),S(a[1],b[0])], im=(a,b)=>{let v=[M(a[0],b[0]),M(a[0],b[1]),M(a[1],b[0]),M(a[1],b[1])];return[v.reduce(min),v.reduce(max)]},id=(a,b)=>{ck(b[0][0]>0n,'division');return im(a,[D(q(1),b[1]),D(q(1),b[0])])},sc=(a,b)=>im(a,I(b));
function ex(R){let x=q(-R,64),s=q(1),t=q(1),lo;for(let k=1;k<=100;k++){t=D(M(t,x),q(k));s=A(s,t);if(k===99)lo=s}let a=[iv(lo)[0],iv(s)[1]];for(let i=0;i<6;i++){let z=im(a,a);a=[iv(z[0])[0],iv(z[1])[1]]}return a}
const fact=n=>{let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f};
function gamma(i,R){return sum(Array.from({length:i+1},(_,j)=>q(fact(i),fact(i-j)*BigInt(R)**BigInt(j+1))))}
function prolate(R){let a=q(R,2),X=ex(R);let integ=terms=>sum(terms.map(([i,j,c])=>j%2? q(0):M(q(2*c,j+1),gamma(i,R))));
let measure=[[2,0,1],[0,2,-1]],moment=[[4,0,1],[0,4,-1],[2,0,-1],[0,2,1]],kn=[[1,0,1],[0,1,-1]];
// Multiply (mu^2-nu^2)(mu^2+nu^2-1), and cancel (mu+nu) for inverse r_A.
let S0=M(M(q(2),pow(a,3)),integ(measure)),M0=M(M(q(2),pow(a,5)),integ(moment)),K0=M(M(q(2),pow(a,2)),integ(kn));
return {s:sc(X,S0),k:sc(X,K0),m:sc(X,M0),coef:[S0.join('/'),K0.join('/'),M0.join('/')],X}}
function sqrtUp(x){ck(x[0]>=0n,'sqrt');let z=ce(x,F*F),a=1n<<BigInt(Math.ceil(z.toString(2).length/2));for(;;){let b=(a+z/a)>>1n;if(b>=a)break;a=b}return q(a*a===z?a:a+1n,F)}
function row(R){const h0=R===10?P('-60059/100000'):P('-567/1000'),h1=q(-3,10),L=R===10?P('-200009180063/200000000000'):P('-250000177773/250000000000'),U=R===10?P('-1000008108208777/1000000000000000'):P('-1000000625101506/1000000000000000'),G=S(h1,h0),w=q(3,8),base=A(M(q(2),h0),q(1,R)),bare=A(base,G);
let p=prolate(R),p2=prolate(R*2),s=p.s,k=p.k,m=p.m,ss=im(s,s),x2=p2.X;
let J=is(I(q(1,R)),sc(x2,q(R+1,R))),ep=is(I(q(-1,2)),id(ia(J,k),ia(I(q(1)),s))),em=is(I(q(-1,2)),id(is(J,k),is(I(q(1)),s)));
ck(C(ep[1],h1)<0n&&C(em[1],h1)<0n,'one body rank');
let eps=D(S(max(ep[1],em[1]),h0),G),def=S(q(1),pow(S(q(1),eps),2));ck(eps[0]>=0n&&C(eps,q(1))<0n,'defect');
let cross=sc(im(s,m),q(2)),ie=id(ia(I(q(6)),cross),ia(I(q(1)),ss)),io=id(is(I(q(6)),cross),is(I(q(1)),ss));ck(C(ie[1],q(7))<0n&&C(io[1],q(7))<0n,'ionic');
let rad=A(pow(S(G,w),2),M(M(M(q(4),G),w),def)),lamRaw=D(S(A(G,w),sqrtUp(rad)),q(2)),lam=q(fl(lamRaw,T),T);
let psd=l=>C(l,G)<=0n&&C(l,M(w,S(q(1),def)))<=0n&&A(S(pow(l,2),M(A(G,w),l)),M(M(G,w),S(q(1),def)))[0]>=0n;
ck(psd(lam)&&!psd(A(lam,q(1,T))),'root bracket');
let pole=A(base,lam);
let jdirect=is(J,ia(sc(p2.s,q(1,8)),sc(p2.k,q(1,4))));
let W0=ia(is(jdirect,sc(J,q(2))),I(q(1,R)));
let norm=is(I(q(1)),ss),trip=ia(I(q(-1)),id(is(ia(W0,sc(im(s,k),q(2))),sc(ss,q(1,R))),norm));
let coarse=ia(I(q(-1)),id(sc(im(s,k),q(2)),norm)),ut=q(ce(trip[1],T),T),gap=S(ut,L),sep=S(pole,ut);
ck(C(U,pole)<0n&&C(ut,pole)<0n&&C(pole,bare)<=0n&&C(sep,q(1,10))>=0n&&C(gap,R===10?q(5,100000):q(1,1000000))<=0n&&C(base,ut)<0n,'gates');
return {R,scale:String(T),source_L:out(I(L)),source_U:out(I(U)),S:out(s),K:out(k),J:out(J),Eplus:out(ep),Eminus:out(em),epsUpper:String(ce(eps,T)),productDefectUpper:String(ce(def,T)),Ieven_d2:out(ie),Iodd_d2:out(io),lambdaLower:String(fl(lam,T)),bareEssentialFloor:String(fl(bare,T)),symmetricOddBareFloor:String(fl(base,T)),otherSpatialPole:String(fl(pole,T)),W0:out(W0),tripletU:String(ce(ut,T)),coarseTripletU:String(ce(coarse[1],T)),tripletGapUpper:String(ce(gap,T)),otherSpatialIsolationLower:String(fl(sep,T)),bareControl:'nonwin'}
}
function rank(){let rows={};for(let a of [1,-1])for(let b of [1,-1]){let swap=a===b?[1]:[1,-1];for(let t of swap){if(a===-1&&b===1)continue;let key=[t,a*b].join(',');rows[key]=(rows[key]||0)+1}}return rows}
let rows=[row(10),row(15)];ck(JSON.stringify(rank())===JSON.stringify({'1,1':2,'1,-1':1,'-1,-1':1}),'ranks');
console.log(JSON.stringify(rows,null,2));