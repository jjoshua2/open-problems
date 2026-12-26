function physical(C,E){
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return[a/g,b/g]},p=x=>{x=String(x);if(x.includes('/'))return r(...x.split('/'));let[a,b='']=x.split('.');return r(BigInt(a+b),10n**BigInt(b.length))},A=([a,b],[c,d])=>r(a*d+b*c,b*d),S=(x,[a,b])=>A(x,[-a,b]),M=([a,b],[c,d])=>r(a*c,b*d),D=([a,b],[c,d])=>r(a*d,b*c),lt=([a,b],[c,d])=>a*d<b*c,min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a,z=r(0),one=r(1),str=x=>x.join('/'),fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b),rd=(x,n=12)=>str(r(fl(x[0]*10n**BigInt(n),x[1]),10n**BigInt(n))),assert=(x,s)=>{if(!x)throw Error(s)};
let sc=10n**60n,I=x=>[fl(x[0]*sc,x[1]),ce(x[0]*sc,x[1])],ad=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>ad(a,neg(b)),mu=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[fl(t.reduce((x,y)=>x<y?x:y),sc),ce(t.reduce((x,y)=>x>y?x:y),sc)]},di=(a,b)=>{if(b[0]<=0n)throw Error('den');let t=a.flatMap(x=>b.map(y=>[fl(x*sc,y),ce(x*sc,y)]));return[t.reduce((x,y)=>x<y[0]?x:y[0],t[0][0]),t.reduce((x,y)=>x>y[1]?x:y[1],t[0][1])]};
function log(x){if(x[0]===x[1])return I(z);if(lt(x,one))return neg(log(D(one,x)));let t=I(D(S(x,one),A(x,one))),t2=mu(t,t),v=t,s=I(z);for(let k=0;k<500;k++){s=ad(s,di(mu(I(r(2)),v),I(r(2*k+1))));v=mu(v,t2)}let tail=di(mu(I(r(2)),v),mu(I(r(1001)),sub(I(one),t2)));return[s[0],s[1]+tail[1]]}
let l2=log(r(2)),l2hi=r(l2[1],sc);assert(lt(l2hi,p('.693148')),'ln2');
let rows=[];
for(let a of E.rows){let j=a.j,g=r(j,10),u=D(r(...a.U),r(100)),trL=min(S(D(g,r(4)),r(1,4)),M(r(-3,4),g)),trH=A(r(1,2),D(g,r(4))),bondL=S(r(-1,4),M(r(3,4),g)),bondH=A(r(3,4),D(g,r(4)));
let all=C.filter(x=>x.j===j),l=all.reduce((x,y)=>max(x,r(y.lo,y.scale)),trL),h=all.reduce((x,y)=>min(x,r(y.hi,y.scale)),trH);assert(lt(l,h),'range');
let negLower=(e,L,H)=>max(z,D(S(L,e),S(H,L))),thermal=[];
for(let T of ['0','.025','.05','.1','.15','.2','.25','.3']){let e=A(u,M(p(T),l2hi)),x=negLower(e,l,h),tr=negLower(e,trL,trH),bond=negLower(e,bondL,bondH);thermal.push({T,lower:rd(x),triple:rd(tr),bond:rd(bond),strict:lt(z,x),gain:lt(tr,x),rescue:tr[0]===0n&&lt(z,x)})}
let physL=min(A(r(-1,2),D(g,r(4))),M(r(-3,4),g)),physH=D(A(one,g),r(4)),range=S(physH,physL),x=D(S(u,physL),range),y=D(S(l,physL),range);assert(lt(z,x)&&lt(x,y)&&lt(y,one),'entropy probability');
let KL=ad(mu(I(x),log(D(x,y))),mu(I(S(one,x)),log(D(S(one,x),S(one,y))))),pin=M(r(2),M(S(y,x),S(y,x)));let ent=r(KL[0],sc);assert(lt(pin,ent),'KL');
rows.push({j,U:str(u),LPT:str(l),UPT:str(h),tripleL:str(trL),tripleH:str(trH),boundBondL:str(bondL),bondH:str(bondH),physL:str(physL),physH:str(physH),entropyNats:rd(ent),entropyBits:rd(r(di(KL,l2)[0],sc)),pinsker:rd(pin),thermal})
}
return{rows,counters:{strict:rows.flatMap(x=>x.thermal).filter(x=>x.strict).length,gain:rows.flatMap(x=>x.thermal).filter(x=>x.gain).length,rescue:rows.flatMap(x=>x.thermal).filter(x=>x.rescue).length}}
}