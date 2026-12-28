function alternate(receipt){
const S=10n**60n,M=10n**20n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),dec=s=>{let n=s[0]==='-',p=(n?s.slice(1):s).split('.'),v=BigInt(p.join(''))*S/10n**BigInt((p[1]||'').length);return n?-v:v},root=x=>{if(!x)return 0n;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let z=(r+x/r)/2n;if(z>=r)return r;r=z}},ru=x=>{let r=root(x);return r*r===x?r:r+1n},cl=x=>x>0n?x:0n;
let result=[],n=0,checked=0;
for(let c of receipt.cases){let [g,w,K,L,U,sep,ordinary,crude]=c.slice(1).map(dec),C=[fl(2n*(U+K+fl(16n*g*g,w))*S,w),ce(2n*(U+K+ce(16n*g*g,w))*S,w)],r=receipt.result.out.find(a=>a.id===c[0]),rows=[],best={};
 if(C[0]!==C[1])throw Error("C rational expected exact");let C0=C[0],frac=r.C.split('/').map(BigInt);if(frac[0]*S!==C0*frac[1]||BigInt(r.Cupper)*M!==C0)throw Error("C match");
 for(let [cls,floor]of [["refined",sep],["ordinary",ordinary],["crude",crude]])for(let [arm,m]of [...[8,16,32,64,128].flatMap(k=>[["taper",k],["sharp",2*k]]),...[512,2048,8192,32768].map(k=>["sharpLarge",k])]){let k=BigInt(m),cap=arm==="taper"?2n*k:k,d=floor-U,p=cl(S-ce(C0,arm==="taper"?k:k+1n)),B=ce(g*ru(8n*S*S),S);
 // exact outward error: g sqrt8 C / (M² sqrtM) or / (2 sqrtm)
 let den=(arm==="taper"?k*k:2n)*root(k*S*S),err=ce(B*C0,den),range=K-L+w*cap+ce(2n*g*ru(8n*cap*S*S),S),
 A=d>0n?cl(fl(d*p,S)-err):0n,dist=fl(A*S,range),ref=r.rows.find(x=>x.cls===cls&&x.arm===arm&&x.m===m);
 if(!ref||ref.active!==(d>0n)||BigInt(ref.cap)!==cap)throw Error("row");
 if(BigInt(ref.probLower)*M>p||BigInt(ref.errUpper)*M<err||BigInt(ref.rangeUpper)*M<range||BigInt(ref.negativeLower)*M>A||BigInt(ref.distanceLower)*M>dist)throw Error("containment "+c[0]+" "+cls+" "+arm+" "+m);
 // at exact rational roots, high-precision fixed may exceed author ceil by positive sub-ulp from rounding; author inequalities above strict or equal verified
 let tick=dist/10n**48n,pass=dist*10000n>=S;if(tick!==BigInt(ref.tick12)||pass!==ref.primary)throw Error("endpoint");
 let row={cls,arm,m,cap:String(cap),prob:String(p),err:String(err),range:String(range),A:String(A),dist:String(dist),tick:String(tick),pass};rows.push(row);let key=cls+"_"+arm;if(!best[key]||BigInt(row.dist)>BigInt(best[key].dist))best[key]=row;n++;checked+=5;
 }
 for(let [k,v]of Object.entries(best))if(v.m!==r.best[k].m||v.tick!==r.best[k].tick12)throw Error("best");
 result.push({id:c[0],C:String(C0),rows,best});
}
return{scale:String(S),n,checked,result}}

console.log(JSON.stringify(alternate(JSON.parse(require("fs").readFileSync(process.argv[2],"utf8"))),null,2));
