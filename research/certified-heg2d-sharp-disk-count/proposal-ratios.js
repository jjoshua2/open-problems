function diskRatio(config,shapes,frozen=null){
let out=[];
function tnum(x){return Number(x[0]*10n**22n/x[1])/1e22}
function upperDec(x,S=10n**20n){let n=x[0]*S/x[1];if(x[0]>0n&&x[0]*S%x[1])n++;return q(n,S)}
function sqrtUp(x){let s=1000000000000n,l=0n,h=s+1n;if(x[0]<0n||cmp(x,q(1))>0n)throw Error("sqrt domain");while(h-l>1n){let m=(l+h)/2n;if(m*m*x[1]<=x[0]*s*s)l=m;else h=m}return q(h,s)}
function wUpper(R,d,mode){let t=D(d,M(q(2),R));if(cmp(t,q(1))>=0n)return q(0);let chord=M(pow(R,2),S(q(1),t));if(mode==="chord")return chord;let dy=D(S(q(1),t),q(16)),v=q(0);for(let j=0;j<16;j++){let u=A(t,M(q(2*j+1,2),dy)),s=S(q(1),pow(u,2));v=A(v,sqrtUp(s))}let lens=M(D(M(q(4),pow(R,2)),pi[0]),M(dy,v));return min(chord,upperDec(lens))}
for(let {shape} of shapes){let H=Hpoly(shape.u),C=P(shape.C),mono=certMonotone(H,P("1.905"),shape.firstRootLo),cache=new Map;
function gl(s){let k=str(s);if(!cache.has(k))cache.set(k,low(Glo(H,s),10n**23n));return cache.get(k)}
function numG(s){let y=s*s,term=s,er=0;for(let j=0;j<40;j++){er+=term/(2*j+1);term*=-y/(j+1)}let hs=H.map(tnum).reverse().reduce((a,b)=>a*y+b,0);return 1-2/Math.sqrt(Math.PI)*er+s*Math.exp(-y)*hs}
for(let rs of config.radii){let R=P(rs),end=M(q(2),R);if(cmp(end,P("1.905"))>0n){out.push({shape:shape.name,R:rs,C:shape.C,result:"outside frozen monotonic core (not global ratio impossibility)"});continue}
for(let mode of ["disk","chord"]){let r0=tnum(R),Mmax=0;for(let i=1;i<=2000;i++){let t=i/2001,s=2*r0*t,g=numG(s),lens=mode==="chord"?r0*r0*(1-t):2*r0*r0/Math.PI*(Math.acos(t)-t*Math.sqrt(1-t*t));if(!(g>0))throw Error("numeric G");Mmax=Math.max(Mmax,s*lens/g)}
let proposed=Math.ceil((Mmax*1.025+1e-8)*1e9),entry=frozen?.find(x=>x.shape===shape.name&&x.R===rs&&x.mode===mode);
if(frozen&&!entry)throw Error("missing frozen ratio");
function cert(lam){let stack=[[q(0),end,0]],cells=0,depth=0,minMargin=null;while(stack.length){let[l,r,d]=stack.pop();cells++;depth=Math.max(depth,d);let G=gl(r);if(G[0]<=0n)throw Error("G");let rhs=M(r,wUpper(R,l,mode)),margin=S(M(lam,G),rhs);if(margin[0]>=0n){minMargin=minMargin===null?margin:min(minMargin,margin);continue}if(d>=18||cells>=8000)return{ok:false,cells,depth};let m=M(q(1,2),A(l,r));stack.push([l,m,d+1],[m,r,d+1])}return{ok:true,cells,depth,minMargin:str(low(minMargin,10n**23n))}}
let chosen=null,res=null,tries=0;for(let i=0;i<(frozen?1:10);i++){chosen=frozen?P(entry.lam):q(proposed,1000000000);res=cert(chosen);tries++;if(res.ok)break;proposed=Math.ceil(proposed*1.05+1)}if(!res.ok)throw Error("ratio proof fail "+shape.name+" "+rs+" "+mode);
out.push({shape:shape.name,R:rs,mode,C:shape.C,lam:str(chosen),cert:res,numericSample:frozen?entry.numericSample:Mmax,tries:frozen?entry.tries:tries,mono})
}}
}
return out;}