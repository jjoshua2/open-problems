function localTJ(){
 const n=9,edges=[];for(let x=0;x<3;x++)for(let y=0;y<3;y++){let i=x*3+y;if(x<2)edges.push([i,i+3]);if(y<2)edges.push([i,i+1])}const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
 function op(n,j,create){let b=1<<j;if(Boolean(n&b)===create)return null;if(create&&(n&(3<<(j&~1))))return null;return[n^b,pc(n&(b-1))%2?-1:1]}
 function nh(n,i){return (n>>(i*2))&3}
 function act(n,cb){let h=0;for(let [i,j]of edges){let a=nh(n,i),b=nh(n,j);if(a&&b&&a!==b){h-=2;cb(n^(3<<(2*i))^(3<<(2*j)),2)}else if(!!a!==!!b){let src=a?i:j,dst=a?j:i,s=(a||b)===1?0:1,u=op(n,2*src+s,false),v=op(u[0],2*dst+s,true);cb(v[0],-8*u[1]*v[1]);}}cb(n,h)}
 let states=[];for(let h=0;h<9;h++)for(let u=0;u<512;u++)if(!(u>>h&1)&&pc(u)===4){let n=0;for(let i=0;i<9;i++)if(i!==h)n+=(u>>i&1?1:2)<<(2*i);states.push(n)}states.sort((a,b)=>a-b);let idx=new Map(states.map((s,i)=>[s,i])),rows=states.map(s=>{let a=[];act(s,(t,h)=>a.push([idx.get(t),h]));return a});if(states.length!==630||rows.some(r=>r.some(([i,h])=>i===undefined)))throw Error('local sector');
 let q=new Float64Array(630).map((x,i)=>Math.sin(i*7919.111)),w=q.slice();for(let it=0;it<1600;it++){let mx=0;for(let i=0;i<630;i++){let v=100*q[i];for(let [j,h]of rows[i])v-=h*q[j];w[i]=v;mx=Math.max(mx,Math.abs(v))}for(let i=0;i<630;i++)w[i]/=mx;[q,w]=[w,q]}
 let v=Array.from(q,x=>BigInt(Math.round(x*1e9))),G=v.reduce((s,x)=>s+x*x,0n),E=rows.reduce((s,r,i)=>s+v[i]*r.reduce((t,[j,h])=>t+v[j]*BigInt(h),0n),0n);return{states,v:v.map(String),G:String(G),E:String(E),site:Number(E)/Number(G)/8/9,edges};
}
module.exports=localTJ;
