function direct(){
let q=[[0,2,2n],[1,1,5n],[2,0,3n]],M=new Map,S=new Map,W=new Map,add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v),f=[1n,1n,2n,6n,24n],fac=s=>s.reduce((a,b)=>a*f[b],1n);
for(let [a,b,c]of q)for(let [d,e,g]of q)S.set([a,b,d,e].join(),c*g);
for(let [k,v]of S){let s=k.split(',').map(Number);for(let [i,j]of [[1,2],[2,1]])if(s[j]){let r=s.slice();r[i]++;r[j]--;add(W,r.join(),v*BigInt(s[j]));}}
for(let [k,v]of S)add(M,k,23n*v);for(let [k,v]of W)add(M,k,2n*v);
let norm=0n,H=0n,wrong=0n;
for(let [k,v]of M){let s=k.split(',').map(Number),z=fac(s);norm+=v*v*z;H+=v*v*z*BigInt(7*s.reduce((a,b)=>a+b*(b-1)/2,0));
for(let [i,j]of [[0,1],[1,0],[1,2],[2,1],[2,3],[3,2],[0,3],[3,0]])if(s[j]){let r=s.slice();r[i]++;r[j]--;let t=-v*BigInt(s[j])*(M.get(r.join())||0n)*fac(r);if(Math.abs(i-j)===3)wrong+=t;else H+=t;}
}return {norm:String(norm),H:String(H),wrong:String(wrong)}}
