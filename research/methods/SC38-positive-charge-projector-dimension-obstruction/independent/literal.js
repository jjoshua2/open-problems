function literalAlt(){
let states=[[-1,0],[-1,1],[0,1]],enc=(s,t=[])=>s.reduce((a,i)=>a|(1n<<BigInt(i+6)),0n)|t.reduce((a,i)=>a|(1n<<BigInt(i+19)),0n);
let pop=x=>{let n=0;while(x){x&=x-1n;n++}return n};
function vec(b,q,ns){let m=new Map;for(let p=0;p<13*ns;p++){let bit=1n<<BigInt(p);if(!(b&bit))continue;let dst=p+q;if(dst<0||dst>=13*ns||Math.floor(dst/13)!==Math.floor(p/13))throw Error("range");let v=b^bit,d=1n<<BigInt(dst);if(v&d)continue;let sign=(-1)**(pop(b&(bit-1n))+pop(v&(d-1n)));v|=d;m.set(v,(m.get(v)||0)+sign)}return m}
function gram(A,q,ns){let V=A.map(b=>vec(b,q,ns));return V.map(v=>V.map(w=>{let z=0;for(let [u,c]of v)z+=c*(w.get(u)||0);return z}))}
let rows=[],A=states.map(s=>enc(s)),B=states.flatMap(s=>states.map(t=>enc(s,t))),checks=0;
for(let q=1;q<=5;q++){let M=gram(A,q,1),N=gram(A,-q,1);if(JSON.stringify(M)!==JSON.stringify(N))throw Error("sign");rows.push({q,M});}
for(let q=1;q<=4;q++){let M=gram(B,q,2),N=gram(B,-q,2);for(let i=0;i<9;i++)for(let j=0;j<9;j++){if(M[i][j]!==N[i][j]||q>2&&M[i][j]!==4*(i===j))throw Error("species");checks++;}}
return {rows,checks};}