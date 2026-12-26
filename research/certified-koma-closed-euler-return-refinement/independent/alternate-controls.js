function independentReturnControls(){
let dirs=[[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]],key=v=>v.join(','),parse=s=>s.split(',').map(Number),out=[];
for(let L of [4,14]){
let step=(v,d)=>v.map((x,i)=>(x+d[i]+L)%L),a=new Map([['0,0,0',1n]]),ret=[1];for(let m=1;m<=12;m++){let b=new Map;for(let [k,c]of a)for(let d of dirs){let x=key(step(parse(k),d));b.set(x,(b.get(x)||0n)+c)}a=b;ret.push(Number(a.get('0,0,0')||0n))}
let walks=0,parents=0,minRootSlack=99,minChildSlack=99;
function check(seq){let set=new Set(seq.map(key)),v=set.size,internal=0;for(let x of set)for(let d of dirs)if(set.has(key(step(parse(x),d))))internal++;let ext=6*v-internal;if(internal<2*(v-1)||ext>4*v+2)throw Error('slots');walks++;minRootSlack=Math.min(minRootSlack,4*v+2-ext);for(let d of dirs)if(!set.has(key(step(seq[0],d)))){parents++;let e=ext-1;if(e>4*v+1)throw Error('child');minChildSlack=Math.min(minChildSlack,4*v+1-e)}}
function dfs(seq){check(seq);if(seq.length===6)return;for(let d of dirs)dfs([...seq,step(seq.at(-1),d)])}dfs([[0,0,0]]);out.push({L,ret,walks,parents,minRootSlack,minChildSlack});
}return out}
function infiniteReturn(){let a=new Map([['0,0,0',1n]]),ret=[1n],d=[[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]];for(let m=1;m<=12;m++){let b=new Map;for(let [s,c]of a){let x=s.split(',').map(Number);for(let e of d){let k=x.map((y,i)=>y+e[i]).join(',');b.set(k,(b.get(k)||0n)+c)}}a=b;if(m%2===0)ret.push(a.get('0,0,0')||0n)}return ret}