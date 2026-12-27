const r=(function(){
const S=10n**15n,P=10n**30n,ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b,floor=(a,b)=>-ceil(-a,b),sqrt=n=>{if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},up=n=>{let q=sqrt(n);return q*q===n?q:q+1n};
function atan(n){let lo=0n,hi=0n;for(let i=0;i<45;i++){let den=BigInt(2*i+1)*n**BigInt(2*i+1),num=i%2?-P:P;lo+=floor(num,den);hi+=ceil(num,den)}return [lo-1n,hi+1n]}
const p=atan(5n),q=atan(239n),pl=16n*p[0]-4n*q[1],pu=16n*p[1]-4n*q[0],kl=floor(100n*pl*S,21n*P),ku=ceil(100n*pu*S,21n*P),vl=floor(10n*S*P,up(42n*pu*P)),vu=ceil(10n*S*P,sqrt(42n*pl*P));
const n2=([x,y])=>x*x+y*y,dist=(a,b)=>n2([a[0]-b[0],a[1]-b[1]]),lex=(a,b)=>a[0]-b[0]||a[1]-b[1],occ=[],orb=[];for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++)orb.push([x,y]);let fill=orb.filter(p=>n2(p)<=5);
for(let s=0;s<2;s++)for(let p of fill)occ.push({s,p});
let K=occ.reduce((m,a)=>m+n2(a.p),0),next=Math.min(...orb.filter(p=>n2(p)>5).map(n2)),pairs=BigInt(occ.length*(occ.length-1)/2);if(K!==136||occ.length!==42||next!==8||pairs!==861n)throw Error('shell');
let rad=new Map;function amp(d){if(!d)throw Error('zero transfer');if(!rad.has(d))rad.set(d,[floor(vl*P,up(BigInt(d)*P*P)),ceil(vu*P,sqrt(BigInt(d)*P*P))]);return rad.get(d)}
let lo=136n*kl-ceil(21n*3900264921n*vu,1000000000n),hi=136n*ku-floor(21n*3900264919n*vl,1000000000n),count=0,zero=0,childMin=Infinity,H=new Map,seen=new Set;
for(let i=0;i<occ.length;i++)for(let j=i+1;j<occ.length;j++){let a=occ[i],b=occ[j],same=a.s===b.s;if(same){let [l,u]=amp(dist(a.p,b.p));lo-=u;hi-=l}
for(let dx=-12;dx<=12;dx++)for(let dy=-12;dy<=12;dy++){let c=[a.p[0]+dx,a.p[1]+dy],d=[b.p[0]-dx,b.p[1]-dy];if([...c,...d].some(x=>Math.abs(x)>10)||n2(c)<=5||n2(d)<=5||(same&&lex(c,d)>=0))continue;let D=dx*dx+dy*dy,E=same?dist(c,b.p):0;if(same&&D===E){zero++;continue}let key=[i,j,...c,...d].join(',');if(seen.has(key))throw Error('duplicated unique removed and added');seen.add(key);count++;let k=K-n2(a.p)-n2(b.p)+n2(c)+n2(d);if(k<142)throw Error('double shell');childMin=Math.min(childMin,k);let id=[k,D,E].join(',');H.set(id,(H.get(id)||0)+1)}}
function check(f,T){let a=floor(kl*BigInt(f-1),BigInt(f)),b=f===5?5n*888993n*S/100000n:f===10?-10n*572817n*S/31250n:floor(-50n*23261343n*S,2968750n),Q=139n*a+b;
if(Q<=T)return {f,T,Q,pass:false};let finite=0n;
for(let [id,m] of H){let [k,D,E]=id.split(',').map(Number),[l,u]=amp(D),A=u;if(E){let [ll,uu]=amp(E);A=u-ll>uu-l?u-ll:uu-l}let den=a*BigInt(k)+b-T;if(den<=0n)throw Error('finite pole');finite+=BigInt(m)*ceil(A*A,den)}
let tail=0n;for(let m=9n;m<=128n;m++){let den=a*(136n+2n*m*m-10n*m)+b-T;if(den<=0n)throw Error('tail pole');tail+=ceil(pairs*vu*vu*8n,m*den)}
if(a*(136n+129n**2n-10n*129n)+b-T<0n)throw Error('integral pole');tail+=ceil(pairs*vu*vu*8n,2n*a*128n**2n);let margin=lo-T-finite-tail;return {f,T,Q,finite,tail,margin,pass:margin>0n}}
let controls=[5,10,50].flatMap(f=>[1680589092n*S/1000000n,1698531274n*S/1000000n].map(T=>check(f,T))),selected=[170799n*S/100n,1708n*S].map(T=>check(5,T));
return JSON.parse(JSON.stringify({S,K,next,pairs,count,zero,childMin,histSize:H.size,diag:[lo,hi],controls,selected},(_,x)=>typeof x==='bigint'?String(x):x));
})();const a={
  "controls": [
    {
      "donor": 5,
      "target": "1680589092000000",
      "R": 10,
      "constants": {
        "pi": [
          "314159265358979323846",
          "314159265358979323847"
        ],
        "L0": [
          "1148681380761311530780",
          "1148681380761311530783"
        ],
        "k": "14959965017094",
        "vu": "870563427552",
        "vl": "870563427551",
        "self": "-71303987957719",
        "a": "11967972013675",
        "b": "44449650000000"
      },
      "Qfloor": "1707997759900825",
      "diag": "1777051891967889",
      "count": 227496,
      "zero": 1132,
      "finite": "8122819061140",
      "tail": "2611279347265",
      "margin": "85728701559484",
      "pass": true
    },
    {
      "donor": 5,
      "target": "1698531274000000",
      "R": 10,
      "constants": {
        "pi": [
          "314159265358979323846",
          "314159265358979323847"
        ],
        "L0": [
          "1148681380761311530780",
          "1148681380761311530783"
        ],
        "k": "14959965017094",
        "vu": "870563427552",
        "vl": "870563427551",
        "self": "-71303987957719",
        "a": "11967972013675",
        "b": "44449650000000"
      },
      "Qfloor": "1707997759900825",
      "diag": "1777051891967889",
      "count": 227496,
      "zero": 1132,
      "finite": "9049007965716",
      "tail": "2641789025126",
      "margin": "66829820977047",
      "pass": true
    },
    {
      "donor": 10,
      "target": "1680589092000000",
      "R": 10,
      "constants": {
        "pi": [
          "314159265358979323846",
          "314159265358979323847"
        ],
        "L0": [
          "1148681380761311530780",
          "1148681380761311530783"
        ],
        "k": "14959965017094",
        "vu": "870563427552",
        "vl": "870563427551",
        "self": "-71303987957719",
        "a": "13463968515384",
        "b": "-183301440000000"
      },
      "Qfloor": "1688190183638376",
      "diag": "1777051891967889",
      "count": 227496,
      "zero": 1132,
      "finite": "8196486547000",
      "tail": "2352429658976",
      "margin": "85913883761913",
      "pass": true
    },
    {
      "donor": 10,
      "target": "1698531274000000",
      "R": 10,
      "Qfloor": "1688190183638376",
      "pass": false,
      "reason": "entire Q floor insufficient"
    },
    {
      "donor": 50,
      "target": "1680589092000000",
      "R": 10,
      "Qfloor": "1646076447260078",
      "pass": false,
      "reason": "entire Q floor insufficient"
    },
    {
      "donor": 50,
      "target": "1698531274000000",
      "R": 10,
      "Qfloor": "1646076447260078",
      "pass": false,
      "reason": "entire Q floor insufficient"
    }
  ],
  "selected": [
    {
      "donor": 5,
      "target": "1707990000000000",
      "R": 10,
      "constants": {
        "pi": [
          "314159265358979323846",
          "314159265358979323847"
        ],
        "L0": [
          "1148681380761311530780",
          "1148681380761311530783"
        ],
        "k": "14959965017094",
        "vu": "870563427552",
        "vl": "870563427551",
        "self": "-71303987957719",
        "a": "11967972013675",
        "b": "44449650000000"
      },
      "Qfloor": "1707997759900825",
      "diag": "1777051891967889",
      "count": 227496,
      "zero": 1132,
      "finite": "9703218138496",
      "tail": "2658275055037",
      "margin": "56700398774356",
      "pass": true
    },
    {
      "donor": 5,
      "target": "1708000000000000",
      "R": 10,
      "Qfloor": "1707997759900825",
      "pass": false,
      "reason": "entire Q floor insufficient"
    }
  ],
  "HF": {
    "ku": "14959965017095",
    "su": "-71303987921072",
    "U": "1777051892005316",
    "pairs": 861
  }
};if(r.count!==227496||r.zero!==1132||r.pairs!=='861'||r.childMin!==142||r.K!==136||r.next!==8)throw Error('census');for(let [p,q] of [[r.controls,a.controls],[r.selected,a.selected]])for(let i=0;i<p.length;i++){let x=p[i],y=q[i];if(x.pass!==y.pass||BigInt(x.Q)<1000n*BigInt(y.Qfloor))throw Error('gate');if(x.pass&&(BigInt(x.finite)>1000n*BigInt(y.finite)||BigInt(x.tail)>1000n*BigInt(y.tail)||BigInt(x.margin)<1000n*BigInt(y.margin)))throw Error('directed')}if(BigInt(r.diag[1])>1000n*BigInt(a.HF.U))throw Error('upper');console.log(JSON.stringify(r,null,2));