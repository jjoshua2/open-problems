function altConstants(){
 const D=10n**30n,R=4n*D,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),rt=n=>{let a=0n,b=1n;while(b*b<=n)b*=2n;while(b-a>1n){let m=(a+b)/2n;if(m*m<=n)a=m;else b=m}return a};
 function w(r,upper){if(r>=R)return 0n;const n=(R-r)**4n*(5n*R*R+8n*r*R+2n*r*r)*D*D,den=5n*R**6n*r;return upper?ce(n,den):fl(n,den);}
 let out=[];for(let x0 of [2188n,2646n]){
  let x=x0*D/1000n,y=24n*D/10n,d0=rt(x*x+y*y),d1=d0+(d0*d0===x*x+y*y?0n:1n),lo=-12n*D/5n+2n*(w(x,false)+w(y,false)+w(d1,false)),hi=-12n*D/5n+2n*(w(x,true)+w(y,true)+w(d0,true));out.push({x0:String(x0),lo:String(lo),hi:String(hi),microFloor:String(fl(lo*1000000n,D)),microCeil:String(ce(hi*1000000n,D))});
 }
 return out;
}