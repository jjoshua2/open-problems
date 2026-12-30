function seamTruth(){
let pc=x=>{let z=0;while(x){x&=x-1;z++}return z},bit=i=>1<<i,sg=(x,i)=>pc(x&(bit(i)-1))%2?-1:1,an=(x,i)=>x&bit(i)?[x^bit(i),sg(x,i)]:null,cr=(x,i)=>((x>>(i&~1))&3)?null:[x|bit(i),sg(x,i)],prod=(x,i,j)=>{let a=an(x,j);if(!a)return null;let b=cr(a[0],i);return b?[b[0],a[1]*b[1]]:null},counter=0,legal=0,exchange=0,diagonal=0;for(let k=0;k<729;k++){let w=0,z=k;for(let i=0;i<6;i++){let x=z%3;z=(z-x)/3;if(x)w|=bit(2*i+x-1)}let a=w&63,b=w>>6,par=pc(a)%2?-1:1;for(let s=0;s<2;s++){for(let dir of [0,1]){let target=dir===0?prod(w,2+s,8+s):prod(w,8+s,2+s),u=dir===0?cr(a,2+s):an(a,2+s),v=dir===0?an(b,2+s):cr(b,2+s),f=u&&v?[u[0]+64*v[0],(dir===0?par:-par)*u[1]*v[1]]:null;if(JSON.stringify(target)!==JSON.stringify(f))throw Error("seam CAR");counter++;if(target)legal++}
let x=prod(w,2+s,2+1-s),y=x?prod(x[0],8+1-s,8+s):null,u=prod(a,2+s,2+1-s),v=prod(b,2+1-s,2+s),f=u&&v?[u[0]+64*v[0],u[1]*v[1]]:null;if(JSON.stringify(y&&[y[0],x[1]*y[1]])!==JSON.stringify(f))throw Error("exchange CAR");exchange++;
let direct=+(!!(w&bit(2+s))&&!!(w&bit(8+1-s))),fact=+(!!(a&bit(2+s))&&!!(b&bit(2+1-s)));if(direct!==fact)throw Error("density");diagonal++}}
return{states:729,hopTests:counter,legal,exchangeTests:exchange,diagonalTests:diagonal}}

console.log(JSON.stringify(seamTruth()));
