function brute(L,a,b,c,d,masks){a=BigInt(a);b=BigInt(b);c=BigInt(c);d=BigInt(d);const N=L*L,bb=[],dd=[],mod=x=>(x%L+L)%L;
for(let y=0;y<L;y++)for(let x=0;x<L;x++){let i=y*L+x;bb.push([i,y*L+mod(x+1)],[i,mod(y+1)*L+x]);dd.push([i,mod(y+1)*L+mod(x+1)],[i,mod(y+1)*L+mod(x-1)]);}
let v=[],C=[],D=0n,H=0n,F=masks.map(()=>0n);
for(let s=0;s<(1<<N);s++){let count=edges=>edges.filter(([i,j])=>((s>>i)&1)===((s>>j)&1)).length;let e=count(bb),f=count(dd),p=a**BigInt(e)*b**BigInt(bb.length-e)*c**BigInt(f)*d**BigInt(dd.length-f);v.push(p);C.push(2*e-bb.length);}
for(let s=0;s<v.length;s++){D+=v[s]*v[s];H-=BigInt(C[s])*v[s]*v[s];for(let i=0;i<N;i++)H-=3n*v[s]*v[s^(1<<i)];for(let i=0;i<masks.length;i++){let q=BigInt(s)&BigInt(masks[i]),par=0;while(q){q&=q-1n;par^=1}F[i]+=par?-v[s]:v[s];}}
return{D:String(D),H:String(H),F:F.map(String)};}