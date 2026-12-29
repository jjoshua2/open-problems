function solve(){
const S=10n**36n,T=10n**12n,F=(a,b)=>{if(b<=0n)throw Error("den");return a/b-(a<0n&&a%b?1n:0n)},C=(a,b)=>-F(-a,b),sqrt=n=>{if(n<0n)throw Error("radicand");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}},ri=(a,b)=>{let x=sqrt(a*S),z=sqrt(b*S);return[x,z*z===b*S?z:z+1n]},q2=ri(2n*S,2n*S);
const cases=[{id:"P6",L:6n,offsets:[[S,S,2n],[4n*S,4n*S,1n]]},{id:"AP8",L:8n,offsets:[[2n*S-q2[1],2n*S-q2[0],2n],[2n*S+q2[0],2n*S+q2[1],2n]]}];
let out=[];for(let c of cases){let {L,offsets}=c;
function deriv(y){let lo=F(L*S,9n),hi=C(L*S,9n);for(let [a,b,w]of offsets){let [l,u]=ri(y+a,y+b);lo-=C(w*S*S,2n*l);hi-=F(w*S*S,2n*u)}return[lo,hi]}
let l=0n,h=8n*S,dl=deriv(l),dh=deriv(h);if(dl[1]>=0n||dh[0]<=0n)throw Error("root bracket");let n=0,amb=0;while(h-l>100n){let m=(l+h)/2n,z=deriv(m);n++;if(z[1]<0n)l=m;else if(z[0]>0n)h=m;else {amb++;let lo=m-100n,hi=m+100n;if(deriv(lo)[1]>=0n||deriv(hi)[0]<=0n)throw Error("ambiguous");l=lo;h=hi;break}}
let dlo=deriv(l),dhi=deriv(h);if(dlo[1]>=0n||dhi[0]<=0n)throw Error("root signs");
let Elo=F(-9n*L*S,16n)+F(L*l,9n),Ehi=C(-9n*L*S,16n)+C(L*h,9n),terms=[];
for(let [a,b,w]of offsets){let [lo,hi]=ri(l+a,h+b);Elo-=w*hi;Ehi-=w*lo;terms.push([String(lo),String(hi),String(w)])}
let tickLo=F(Elo*T,S),tickHi=C(Ehi*T,S);out.push({id:c.id,offsets:offsets.map(t=>t.map(String)),iterations:n,ambiguous:amb,y:[String(l),String(h)],derivLo:dlo.map(String),derivHi:dhi.map(String),terms,energy:[String(Elo),String(Ehi)],ticks:[String(tickLo),String(tickHi)]})}
return {scale:String(S),sqrt2:q2.map(String),out}}
if(typeof module!=="undefined"&&require.main===module)console.log(JSON.stringify(solve(),null,2));