function altRank(){
const ch=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-k+j)/BigInt(j);return v},pop=m=>{let r=0;while(m){r++;m&=m-1}return r},add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v);
let row=new Map([["0,0",1n],["8,0",1n]]);for(let p=1;p<8;p++)for(let k=1;k<=Math.min(p,8-p);k++){let num=8n*ch(p-1,k-1)*ch(7-p,k-1);if(num%BigInt(k))throw Error("nonint");row.set(p+","+2*k,num/BigInt(k))}
let tile=new Map(),D=new Map();for(let a=0;a<16;a++){let p=pop(a),c=pop(a&(a>>1));D.set(a+","+p+","+c,1n)}
for(let j=1;j<4;j++){let E=new Map();for(let [key,v] of D){let [a,p,c]=key.split(",").map(Number);for(let b=0;b<16;b++)add(E,b+","+(p+pop(b))+","+(c+pop(b&(b>>1))+pop(a&b)),v)}D=E}for(let [key,v] of D){let [,p,c]=key.split(",");add(tile,p+","+c,v)}
function conv(m,k){let d=new Map([["0,0",1n]]);for(let j=0;j<k;j++){let e=new Map();for(let [a,u] of d){let[p,c]=a.split(",").map(Number);for(let[b,v]of m){let[q,d]=b.split(",").map(Number);if(p+q<=32)add(e,(p+q)+","+(c+d),u*v)}}d=e}return d}
let h=Array(65).fill(0n),z=Array(97).fill(0n);for(let [k,v] of conv(row,8)){let[p,c]=k.split(",").map(Number);if(p===32)h[c]=v}for(let[k,v]of conv(tile,4)){let[p,c]=k.split(",").map(Number);if(p===32)z[c]=v}
let dim=ch(64,32);if(h.reduce((a,b)=>a+b,0n)!==dim||z.reduce((a,b)=>a+b,0n)!==dim)throw Error("rank");
let rows=[];for(let b=0;b<=56;b++){let E=128-2*b,H=2n*h.slice(0,Math.floor(E/2)+1).reduce((a,b)=>a+b,0n),T=16n*z.slice(Math.ceil(3*b/4)).reduce((a,b)=>a+b,0n),M=0n;for(let j=0;j<=32;j++){if(j>E/4||j%2)continue;
 // choose left occupied/right occupied within pair, independent matchings counting by j and complementary occupied double pairs
 M+=4n*ch(32,j)*ch(32-j,(32-j)/2)*(1n<<BigInt(j))}
 rows.push({b,row:String(H),tile:String(T),matching:String(M),rank:String([dim,H,T,M,b===56?16n:dim].reduce((a,b)=>a<b?a:b))})}
return{dim:String(dim),horizontal:h.map(String),tile:z.map(String),rows};
}