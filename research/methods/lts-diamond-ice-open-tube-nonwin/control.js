function literalControl(){
 let out=[];for(let L of [1,2]){let w=2,n=4*L,edges=[];for(let z=0;z<L;z++)for(let y=0;y<2;y++)for(let x=0;x<2;x++){let i=x+2*y+4*z;edges.push([i,n+i]);if(x)edges.push([i,n+i-1]);if(y)edges.push([i,n+i-2]);if(z)edges.push([i,n+i-4]);}
 let X=0n,evenCount=0;for(let m=0;m<1<<edges.length;m++){let d=new Int8Array(2*n);for(let j=0;j<edges.length;j++)if(m>>j&1){d[edges[j][0]]++;d[edges[j][1]]++}if(d.some(x=>x%2))continue;evenCount++;let g=d.filter(x=>x===0||x===4).length;X+=3n**BigInt(g)}
 let T=matrix(2).mat,expected=L===1?BigInt(T[0][0]):T[0].reduce((s,x,i)=>s+BigInt(x)*BigInt(T[i][0]),0n);if(X!==expected)throw Error("direct control");out.push({L,edges:edges.length,evenCount,sum:String(X),expected:String(expected)});}return out;
}