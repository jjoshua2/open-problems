function histAlt(){
let hs=[],out=[],groups=new Map(),H=new Map();for(let y=-24;y<=24;y++)for(let x=-24;x<=24;x++){let q={x,y,k:x*x+y*y};if(Math.abs(x)<=1&&Math.abs(y)<=1)hs.push(q);else out.push(q)}let key=(a,b)=>[a.x+b.x,a.y+b.y].join(','),dist=(a,b)=>(a.x-b.x)**2+(a.y-b.y)**2;for(let a of hs)for(let b of hs){let k=key(a,b),v=H.get(k)||[];v.push([a,b]);H.set(k,v)}
let op=0,same=0;for(let i=0;i<out.length;i++)for(let j=i+1;j<out.length;j++){let a=out[i],b=out[j],v=H.get(key(a,b));if(!v)continue;for(let [h,k]of v){let K=24+a.k+b.k-h.k-k.k,d=dist(a,h),e=dist(a,k),f=dist(b,h);if(K<28||K%2)throw Error('K');function add(d,e,n){let q=[K,d,e].join(',');groups.set(q,(groups.get(q)||0)+n)}
add(d,0,1);add(f,0,1);op+=2;if(h.x<k.x||(h.x===k.x&&h.y<k.y)){add(Math.min(d,e),Math.max(d,e),2);same+=2}}}
return{op,same,hist:[...groups].map(([k,v])=>[...k.split(',').map(Number),v]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2])}}
