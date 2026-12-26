const fs=require('fs');const source=JSON.parse(fs.readFileSync('witness_rows.json','utf8')),ctrl=JSON.parse(fs.readFileSync('controls.json','utf8')),prior=JSON.parse(fs.readFileSync('prior_rows.json','utf8')),trans=JSON.parse(fs.readFileSync('transfer.json','utf8'));
const S=10n**60n;
function need(b,m){if(!b)throw Error(m)}
function fl(a,b){need(b>0n,"denom");let q=a/b;return a<0n&&a%b?q-1n:q}
function ce(a,b){return -fl(-a,b)}
function frac(a,b=1n){if(b<0n){a=-a;b=-b}return[fl(a*S,b),ce(a*S,b)]}
function parse(s){let[a,b='1']=s.split('/');return frac(BigInt(a),BigInt(b))}
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]],neg=x=>[-x[1],-x[0]],sub=(x,y)=>add(x,neg(y)),min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
function mul(x,y){let p=x.flatMap(a=>y.map(b=>a*b));return[fl(min(p),S),ce(max(p),S)]}
function div(x,y){need(y[0]>0n||y[1]<0n,"zero interval");let p=x.flatMap(a=>y.map(b=>b>0n?[a*S,b]:[-a*S,-b]));return[min(p.map(([a,b])=>fl(a,b))),max(p.map(([a,b])=>ce(a,b)))]}
const I=n=>frac(BigInt(n)),one=I(1),zero=I(0);function root(x,p){let K=BigInt(p);function f(q){let l=0n,h=S;while(h**K<=q*S**(K-1n))h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m**K<=q*S**(K-1n))l=m;else h=m}return[l,h]}return[f(x[0])[0],f(x[1])[1]]}
function at(d){let q=frac(1n,BigInt(d)),q2=mul(q,q),term=q,sum=zero;for(let n=0;n<80;n++){let v=div(term,I(2*n+1));sum=add(sum,n%2?neg(v):v);term=mul(term,q2)}let next=div(term,I(161));return[sum[0],sum[1]+next[1]]}
const pi=sub(mul(I(16),at(5)),mul(I(4),at(239)));
function expneg(x){need(x[0]>=0n,"exp");function end(a){let t=[a,a],k=0;while(t[1]>S){t=div(t,I(2));k++}let term=one,sum=one;for(let j=1;j<=64;j++){term=div(mul(term,t),I(j));sum=add(sum,j%2?neg(term):term)}let next=div(mul(term,t),I(65));sum=[sum[0]-next[1],sum[1]];for(let i=0;i<k;i++)sum=mul(sum,sum);return sum}return[end(x[1])[0],end(x[0])[1]]}
function erfcR(q){let x=mul(pi,I(q));if(q>12)return[0n,div(expneg(x),x)[1]];function f(a){let t=[a,a],term=one,sum=one;for(let j=1;j<=240;j++){term=div(mul(term,t),I(j));sum=add(sum,j%2?neg(div(term,I(2*j+1))):div(term,I(2*j+1)))}let next=div(div(mul(term,t),I(241)),I(483));return[sum[0]-next[1],sum[1]]}let ss=[f(x[1])[0],f(x[0])[1]];return sub(div(one,root(I(q),2)),mul(I(2),ss))}
let ar=new Map,bg=new Map;for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++)for(let z=-3;z<=3;z++)if(x||y||z){let q=9*x*x+9*y*y+4*z*z;ar.set(q,(ar.get(q)||0)+1)}
for(let x=-18;x<=18;x++)for(let y=-18;y<=18;y++)for(let z=-18;z<=18;z++)if(x||y||z){let q=4*x*x+4*y*y+9*z*z;bg.set(q,(bg.get(q)||0)+1)}
let xi=frac(-37n,18n);for(let[q,c]of ar)xi=add(xi,mul(I(c),erfcR(q)));for(let[q,c]of bg){let v=mul(pi,frac(BigInt(q),36n));xi=add(xi,div(mul(I(c),expneg(v)),mul(I(18),v)))}
// independent Gaussian positive tails using union bound and individual real/reciprocal scaling.
function tail(a,n,pref){let x=mul(pi,a),all=add(one,div(mul(I(2),expneg(x)),sub(one,expneg(mul(I(3),x))))),out=div(mul(I(2),expneg(mul(I(n*n),x))),sub(one,expneg(mul(I(2*n+1),x))));return mul(mul(I(3*pref),out),mul(all,all))}
let tr=tail(I(4),4,1),tg=tail(frac(1n,9n),19,1);xi=add(xi,[0n,tr[1]+tg[1]]);const L0=root(mul(I(576),pi),3);
function exactV(r){let v=zero;for(let[m,c]of Object.entries(r.V))v=add(v,frac(BigInt(c),BigInt(m)*BigInt(r.Z)));return v}
function energy(r,rs){let L=mul(L0,parse(String(rs))),T=frac(BigInt(r.T),BigInt(r.Z)),V=exactV(r);return add(div(add(div(mul(mul(I(2),mul(pi,pi)),T),mul(L,L)),div(mul(I(12),V),mul(pi,L))),I(36)),div(mul(I(3),xi),L))}
function rounded(x){let A=S/(10n**12n);return[fl(x[0],A).toString(),ce(x[1],A).toString()]}
function same(x,y){return x[0]===y[0]&&x[1]===y[1]}function endpoints(r){let w=r.map(parse);return[rounded(w[0])[0],rounded(w[1])[1]]}
const controls=source.map((r,i)=>{let e=energy(r,r.rs),want=ctrl[i];let old=parse(prior.find(x=>String(x.rs)===String(r.rs)).best[0]);need(e[1]<old[0],"prior improvement");need(same(rounded(e),endpoints(want.energy)),"control rounded endpoint");return{ch:r.ch,count:r.count,mode:r.mode,rs:r.rs,rounded:rounded(e)}})
let selected=source.filter(r=>r.ch.join(',')==='1,0,1,1'&&r.count===16&&r.mode==='complete');const transfer=trans.map(r=>{let c=selected.map(w=>[energy(w,r.rs),w.rs]).sort((a,b)=>a[0][1]<b[0][1]?-1:1),[e,w]=c[0];need(w===r.witness_rs&&same(rounded(e),endpoints(r.U)),"transfer endpoint");need(e[1]<parse(r.prior[0])[0]&&parse(r.nominal_best)[1]<e[0],"comparators");return{id:r.id,w,rounded:rounded(e)}})
for(let rs of [10,100]){let main=energy(selected.find(r=>r.rs===rs),rs);for(let r of source.filter(r=>r.rs===rs&&!(r.ch.join(',')==='1,0,1,1'&&r.count===16&&r.mode==='complete')))need(main[1]<energy(r,rs)[0],"selected control")}
console.log(JSON.stringify({scale:String(S),xi:xi.map(String),tails:[tr[1].toString(),tg[1].toString()],controls,transfer},null,2));