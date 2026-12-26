function altGeometry(){
 let e=[],nb=Array.from({length:64},()=>[]);for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){let x=Math.abs(i%8-j%8),y=Math.abs((i>>3)-(j>>3));if(x===0&&(y===1||y===7)||y===0&&(x===1||x===7)){e.push([i,j]);nb[i].push(j);nb[j].push(i)}}if(e.length!==128||nb.some(x=>x.length!==4))throw Error("graph");
 let B=i=>1n<<BigInt(i),get=(m,i)=>Number((m>>BigInt(i))&1n),pop=m=>{let p=0;for(;m;m&=m-1n)p++;return p},C=m=>e.reduce((s,[i,j])=>s+get(m,i)*get(m,j),0);
 let stripe=[];for(let d=0;d<2;d++)for(let o=0;o<8;o++){let m=0n;for(let i=0;i<64;i++)if((((d?i%8:i>>3)-o+8)%8)<4)m|=B(i);if(pop(m)!==32||C(m)!==56)throw Error("stripe");stripe.push(m)}
 if(new Set(stripe).size!==16)throw Error("stripe count");
 let masks=[...stripe],check=0,wrapPos=0,wrapNeg=0,local=0,maxjump=0;
 let cb=0n;for(let i=0;i<64;i++)if(((i%8)+(i>>3))%2)cb|=B(i);masks.push(cb,cb^((1n<<64n)-1n));
 // alternate 64 fixed-rank seeded permutation controls
 let s=391047;for(let h=0;h<64;h++){let a=[];let m=0n;for(let i=0;i<64;i++)a.push(i);for(let i=0;i<32;i++){s=(Math.imul(s,1103515245)+12345)>>>0;let j=i+s%(64-i);[a[i],a[j]]=[a[j],a[i]];m|=B(a[i])}masks.push(m)}
 for(let [i,j] of e){let n=[...nb[i].filter(k=>k!==j),...nb[j].filter(k=>k!==i)];if(new Set([...n,i,j]).size!==8)throw Error("alias");for(let k=0;k<64;k++)for(let d=0;d<2;d++){let u=d?i:j,v=d?j:i,m=B(u);for(let l=0;l<6;l++)if(k>>l&1)m|=B(n[l]);let a=nb[u].filter(w=>get(m,w)).length,b=nb[v].filter(w=>!get(m,w)).length,mp=m^B(u)^B(v);if(C(mp)-C(m)!==3-a-b)throw Error("delta");local++}}
 for(let m of masks){let c=C(m),d=0,q=0,non=[0,0];for(let [i,j] of e){if(get(m,i)===get(m,j))continue;let u=get(m,i)?i:j,v=get(m,i)?j:i,a=nb[u].filter(w=>get(m,w)).length,b=nb[v].filter(w=>!get(m,w)).length,mp=m^B(u)^B(v);d++;q+=12/(4-a)+12/(4-b);non[0]+=Number(a>0);non[1]+=Number(b>0);if(C(mp)-c!==3-a-b)throw Error("jump");maxjump=Math.max(maxjump,Math.abs(3-a-b));
 // actual CAR by prefix occupation parity including seam. Reverse must agree with closed interval sign.
 let sign=(pop(m&(B(u)-1n))+pop((m^B(u))&(B(v)-1n)))%2?1:-1,rev=(pop(mp&(B(v)-1n))+pop((mp^B(v))&(B(u)-1n)))%2?1:-1,between=pop(m&((B(Math.max(u,v))-1n)^(B(Math.min(u,v)+1)-1n)));if(sign!==rev||sign!==(between%2?1:-1))throw Error("CAR");if(Math.abs(u%8-v%8)===7||Math.abs((u>>3)-(v>>3))===7){if(sign>0)wrapPos++;else wrapNeg++}check++}
 let bn=0;if(c){bn=999;for(let n=1;n<=Math.min(32,2*c);n++){let L=16;for(let p=2;p<=16;p++)if(Math.floor(p*p/4)>=n)L=Math.min(L,2*p);if(4*n-2*c>=L)bn=Math.min(bn,4*n-2*c)}}if(d!==128-2*c||q>768||non.some(x=>x<bn))throw Error("degree");}
 let matching=new Map(),tiles=new Map(),key=(i,j)=>Math.min(i,j)+","+Math.max(i,j);for(let [i,j] of e){let a=i%8,b=j%8,c=i>>3,d=j>>3;let p=a!==b?(b-a===1?a:b): (d-c===1?c:d),k=(a!==b?0:2)+(p%2);if(!matching.has(k))matching.set(k,new Set());let z=matching.get(k);if(z.has(i)||z.has(j))throw Error("matching");z.add(i);z.add(j);
 let n=0;for(let x=0;x<4;x++)for(let y=0;y<4;y++){let T=w=>Math.floor(((w%8-x+8)%8)/4)+2*Math.floor((((w>>3)-y+8)%8)/4);if(T(i)===T(j))n++}if(n!==12)throw Error("tile");tiles.set(key(i,j),n)}
 if(matching.size!==4||[...matching.values()].some(x=>x.size!==64)||tiles.size!==128)throw Error("cover");
 return {edges:e.length,stripes:stripe.length,local,maskCount:masks.length,CAR:check,maxjump,wrapPos,wrapNeg,tileIncidence:12,matchings:4}
}