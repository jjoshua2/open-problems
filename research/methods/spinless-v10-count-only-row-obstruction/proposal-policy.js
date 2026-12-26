function search(){const L=6,N=36,k=13,CM=9,nei=Array.from({length:N},(_,i)=>{let x=i%L,y=i/L|0;return [y*L+(x+1)%L,y*L+(x+L-1)%L,((y+1)%L)*L+x,((y+L-1)%L)*L+x]});let rng=99887766,next=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296},pool=Array.from({length:26},()=>new Map);
function hist(a){let d=nei.map(n=>n.reduce((s,j)=>s+a[j],0)),C=d.reduce((s,z,i)=>s+a[i]*z,0)/2,h=Array(7).fill(0);for(let i=0;i<N;i++)if(a[i])for(let j of nei[i])if(!a[j])h[d[j]-1-d[i]+3]++;return[C,h]}
function save(a,H){let [C,h]=H,key=h.join(',');if(C<=CM&&!pool[C].has(key))pool[C].set(key,{a:a.slice(),h})}
function random(){let a=Array(N).fill(0),p=k;while(p){let i=Math.floor(N*next());if(!a[i]){a[i]=1;p--}}return a}
function score(H,w){let[C,h]=H,v=-10*C;for(let d=-3;d<=3;d++)if(h[d+3])v+=h[d+3]*w[Math.min(C+d,CM)]/w[Math.min(C,CM)];return v}
for(let i=0;i<5000;i++){let a=random();save(a,hist(a))}
let w=Array(CM+1).fill(1);for(let c=0;c<CM;c++)w[c+1]=w[c]*Math.min(1,.35+.04*c);
function expand(w){for(let target=0;target<=CM;target++){let best=Array.from(pool[target].values()).sort((a,b)=>score([target,b.h],w)-score([target,a.h],w))[0];for(let run=0;run<5;run++){let a=best?best.a.slice():random(),H=hist(a),e=score(H,w)-100*Math.abs(H[0]-target);for(let t=0;t<1200;t++){let i=Math.floor(N*next()),j=Math.floor(N*next());if(a[i]===a[j])continue;[a[i],a[j]]=[a[j],a[i]];let K=hist(a),f=score(K,w)-100*Math.abs(K[0]-target),T=3*(1-t/1200)+.1;if(f>e||next()<Math.exp((f-e)/T)){e=f;H=K;save(a,H)}else[a[i],a[j]]=[a[j],a[i]]}}}}
let log=[],policy=[];
for(let round=0;round<4;round++){expand(w);for(let it=0;it<300;it++){let z=[],p=[];for(let c=0;c<=CM;c++){let b=-Infinity,bp=null;for(let row of pool[c].values()){let t=(100-10*c)*w[c];for(let d=-3;d<=3;d++)if(row.h[d+3]&&c+d<=CM)t+=row.h[d+3]*w[c+d];if(t>b){b=t;bp=row}}z[c]=b>0?b:0;p[c]=bp}let scale=z[0];for(let i=0;i<=CM;i++)w[i]=z[i]/scale;if(it===299){policy=p;log.push({round,lambda:scale,E:100-scale,pool:pool.map(x=>x.size)})}}}
return {w,policy,log}}
