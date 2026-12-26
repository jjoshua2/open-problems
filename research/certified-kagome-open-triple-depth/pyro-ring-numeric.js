function ring(){
 const p=Array.from({length:6},(_,i)=>3**i),states=[],idx=new Map;for(let n=0;n<729;n++){let m=0;for(let i=0;i<6;i++)m+=Math.floor(n/p[i])%3-1;if(!m){idx.set(n,states.length);states.push(n);}}
 function H(v){let w=new Float64Array(729);for(let n=0;n<729;n++){let a=v[n];if(!a)continue;for(let j=0;j<6;j++){let i=(j+1)%6,m=Math.floor(n/p[j])%3-1,k=Math.floor(n/p[i])%3-1;w[n]+=a*m*k;if(m<1&&k>-1)w[n+p[j]-p[i]]+=a;if(m>-1&&k<1)w[n-p[j]+p[i]]+=a;}}return w}
 let v=new Float64Array(729);for(let n of states){let par=0;for(let i=0;i<6;i+=2)par+=Math.floor(n/p[i])%3;v[n]=par%2?-1:1;}
 for(let k=0;k<300;k++){let w=H(v);for(let n=0;n<729;n++)w[n]=20*v[n]-w[n];let d=Math.hypot(...w);for(let n=0;n<729;n++)v[n]=w[n]/d}
 let h=H(v),e=v.reduce((s,z,i)=>s+z*h[i],0),q=[...v].map(x=>Math.round(x*1e9));return {q,e};}
function moments(q){
const P=Array.from({length:6},(_,i)=>3**i),V=Float64Array.from(q,x=>x/Math.hypot(...q));
function spin(v,j,s){let w=new Float64Array(729);for(let n=0;n<729;n++){let a=v[n],m=Math.floor(n/P[j])%3-1;if(s===0)w[n]+=a*m;else if(m+s>=-1&&m+s<=1)w[n+s*P[j]]+=a;}return w}
function T(v,j,s){let a=spin(v,j,s),b=spin(v,(j+5)%6,s);return a.map((z,i)=>z+b[i])}
function H(v){let w=new Float64Array(729);for(let n=0;n<729;n++){let a=v[n];if(!a)continue;for(let j=0;j<6;j++){let i=(j+1)%6,m=Math.floor(n/P[j])%3-1,k=Math.floor(n/P[i])%3-1;w[n]+=a*m*k;if(m<1&&k>-1)w[n+P[j]-P[i]]+=a;if(m>-1&&k<1)w[n-P[j]+P[i]]+=a;}}return w}
let dot=(a,b)=>a.reduce((s,z,i)=>s+z*b[i],0);
let terms=[0,1,-1].map(s=>[T(V,0,s),T(V,0,-s)]),G=0,H0=0,H1=0;
for(let [a,b] of terms)for(let [c,d]of terms){G+=dot(a,c)*dot(b,d);H0+=dot(a,H(c))*dot(b,d)+dot(a,c)*dot(b,H(d));for(let s of [0,1,-1])H1+=dot(a,T(c,0,s))*dot(b,T(d,0,-s));}
let E=dot(V,H(V)),delta=H0+H1-2*E*G;return {E,G,H0,H1,delta};}
module.exports={ring,moments};
