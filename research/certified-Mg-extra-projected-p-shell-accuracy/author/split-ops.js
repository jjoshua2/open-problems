function splitOps(m){
let n=m.n,B=2**n,mask=B-1,pc=x=>{let n=0;while(x){x&=x-1;n++}return n},up=x=>x%B,down=x=>Math.floor(x/B),pack=(u,d)=>u+B*d;
function list(u,d){let a=[];for(let i=0;i<n;i++)if(u>>i&1)a.push(i);for(let i=0;i<n;i++)if(d>>i&1)a.push(i+n);return a}
let occ=x=>list(up(x),down(x)),diffOcc=(x,y)=>list(up(x)&~up(y),down(x)&~down(y)),sharedOcc=(x,y)=>list(up(x)&up(y),down(x)&down(y)),diffCount=(x,y)=>pc(up(x)^up(y))+pc(down(x)^down(y));
function parity(x){return occ(x).reduce((v,i)=>v^m.par[i%n],0)}
function car(x,rem,add){let u=up(x),d=down(x),s=1;for(let [arr,create]of [[rem,false],[add,true]])for(let i of arr){let isDown=i>=n,j=i%n,b=1<<j,word=isDown?d:u;if(!!(word&b)===create)throw Error('CAR occupancy');let p=pc(word&(b-1))+(isDown?pc(u):0);if(p%2)s=-s;word^=b;if(isDown)d=word;else u=word}return[pack(u,d),s]}
function admissible(x){if(!Number.isSafeInteger(x)||x<0||x>=B*B)return false;let u=up(x),d=down(x),k=pc(u&~63)+pc(d&~63),news=(u|d)&~32767;return pc(u)===6&&pc(d)===6&&(u&1)&&(d&1)&&parity(x)===0&&k<=3&&(!news||k<=2)}
function buildWords(){let a=[];for(let x=1;x<B;x+=2)if(pc(x)===6){let cost=pc(x&~63);if(cost>3)continue;let p=0;for(let j=0;j<n;j++)if(x>>j&1)p^=m.par[j];a.push({x,cost,p,news:!!(x&~32767)})}let words=[];for(let u of a)for(let d of a){let k=u.cost+d.cost;if(u.p===d.p&&k<=3&&(!(u.news||d.news)||k<=2))words.push(pack(u.x,d.x))}return words}
return {n,B,pc,up,down,pack,occ,diffOcc,sharedOcc,diffCount,parity,car,admissible,buildWords}}
