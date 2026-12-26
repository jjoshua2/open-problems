function alt(exact,cert,ids){
let gcd=(x,y)=>{while(y){[x,y]=[y,x%y]}return x<0n?-x:x};class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero");if(b<0){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g}add(o){return new Q(this.a*o.b+o.a*this.b,this.b*o.b)}sub(o){return this.add(new Q(-o.a,o.b))}mul(o){o=Q.cast(o);return new Q(this.a*o.a,this.b*o.b)}div(o){o=Q.cast(o);return new Q(this.a*o.b,this.b*o.a)}cmp(o){o=Q.cast(o);let z=this.a*o.b-this.b*o.a;return z<0n?-1:z>0n?1:0}str(){return this.a+'/'+this.b}floor(d){let z=this.a*d,t=z/this.b;return String(t-(z<0n&&z%this.b?1n:0n))}static cast(o){if(o instanceof Q)return o;return new Q(o)}}
function parse(s){s=String(s);if(s.includes('/'))return new Q(...s.split('/'));if(!s.includes('.'))return new Q(s);let [a,b]=s.split('.');return new Q(a+b,10n**BigInt(b.length))}
let C=[],S=[],T=[];function add(w,p,open1,open2,h,E,src){let x={w,p,h,E,src};if(open1&&open2)C.push(x);else if(open1&&!open2&&p>=4&&p%2===0)S.push({...x,E:E.div(p)});else if(!open1&&!open2&&w>=4&&p>=4&&w%2===0&&p%2===0)T.push({...x,E:E.div(w*p)})}
for(let line of exact.trim().split('\n')){let [w,p,o1,o2,h,E]=line.trim().split(/\s+/);w=Number(w);p=Number(p);let H=parse(h),e=parse(E);add(w,p,o1==='1',o2==='1',H,e,line);add(p,w,o2==='1',o1==='1',H,e,line)}
for(let [name,a]of Object.entries(cert)){let m=name.match(/^(\d+)x(\d+)([po])([po])$/);let w=Number(m[1]),p=Number(m[2]);for(let [h,s]of Object.entries(a)){let H=parse(h),e=parse(s).mul(w*p);add(w,p,m[3]==='o',m[4]==='o',H,e,name+' '+h+' '+s);add(p,w,m[4]==='o',m[3]==='o',H,e,name+' '+h+' '+s)}}
function maximize(A,h){let best=null;function push(e,from){if(!best||e.cmp(best.e)>0)best={e,from}}
for(let a of A){if(a.h.cmp(h)===0)push(a.E,[a.src]);if(a.h.cmp(h)>=0)continue;for(let b of A){if(b.h.cmp(h)<=0)continue;let e=a.E.mul(b.h.sub(h)).add(b.E.mul(h.sub(a.h))).div(b.h.sub(a.h));push(e,[a.src,b.src])}}return best}
let widths=[...new Set(S.map(x=>x.w))],corners=[...new Set(C.map(x=>x.w+','+x.p))];
let outputs=[];for(let id of ids){let m=id.match(/square_(\d+)_([OP])_(.*)$/);let N=Number(m[1]),L=Math.sqrt(N),h=parse(m[3]),open=m[2]==='O';if(!Number.isInteger(L)||!open&&L%2)throw Error("shape");let E=maximize(T.filter(x=>open||x.w<=L&&x.p<=L),h),rows=[],best;
if(!open){best={e:E.e,source:E.from};}
else{for(let p of corners){let [a,b]=p.split(',').map(Number);if(a%2||b%2||Math.max(a,b)>L)continue;let c=maximize(C.filter(x=>x.w===a&&x.p===b),h),s=maximize(S.filter(x=>x.w===a),h);if(!c||!s)continue;
for(let k of widths){if(k>L||k%2)continue;let z=maximize(S.filter(x=>x.w===k),h);if(!z)continue;let area=a*b+(L-b)*a+(L-a)*k+(L-a)*(L-k);if(area!==N)throw Error("area");let e=c.e.add(s.e.mul(L-b)).add(z.e.mul(L-a)).add(E.e.mul((L-a)*(L-k))).div(N),row={a,b,k,e,source:[c.from,s.from,z.from,E.from]};rows.push(row);if(!best||e.cmp(best.e)>0)best=row;}}}
outputs.push({id,raw:best.e.str(),scaledFloor:best.e.floor(10000000n),rawTotal:best.e.mul(N).str(),outwardTotal:new Q(best.e.floor(10000000n),10000000n).mul(N).str(),a:best.a,b:best.b,k:best.k,source:best.source,all:rows.map(x=>({a:x.a,b:x.b,k:x.k,raw:x.e.str()}))}
)}
return outputs
}