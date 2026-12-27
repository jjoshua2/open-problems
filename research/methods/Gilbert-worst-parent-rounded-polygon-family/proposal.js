
function hull(points){points=points.slice().sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let P=[];for(let p of points){if(P.length&&Math.hypot(p[0]-P.at(-1)[0],p[1]-P.at(-1)[1])<1e-12)continue;P.push(p)}
const cross=(o,a,b)=>(a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0]);let lo=[],hi=[];for(let p of P){while(lo.length>1&&cross(lo.at(-2),lo.at(-1),p)<=1e-12)lo.pop();lo.push(p)}for(let p of [...P].reverse()){while(hi.length>1&&cross(hi.at(-2),hi.at(-1),p)<=1e-12)hi.pop();hi.push(p)}return lo.slice(0,-1).concat(hi.slice(0,-1))}
function diskArea(poly,cx,cy){let sum=0;for(let i=0;i<poly.length;i++){let a=[poly[i][0]-cx,poly[i][1]-cy],b=[poly[(i+1)%poly.length][0]-cx,poly[(i+1)%poly.length][1]-cy],dx=b[0]-a[0],dy=b[1]-a[1],A=dx*dx+dy*dy,B=2*(a[0]*dx+a[1]*dy),C=a[0]*a[0]+a[1]*a[1]-1,D=B*B-4*A*C,T=[0,1];
 if(D>0){let r=Math.sqrt(D);for(let z of [(-B-r)/(2*A),(-B+r)/(2*A)])if(z>0&&z<1)T.push(z)}T.sort((a,b)=>a-b);
 for(let k=0;k<T.length-1;k++){let l=T[k],r=T[k+1],x=a[0]+l*dx,y=a[1]+l*dy,u=a[0]+r*dx,v=a[1]+r*dy,m=(l+r)/2,X=a[0]+m*dx,Y=a[1]+m*dy,cross=x*v-y*u;sum+=(X*X+Y*Y<=1?cross:Math.atan2(cross,x*u+y*v))/2}
 }return sum}
function polygon(s,R){let points=[];for(let j=0;j<R.length;j++){let t=j*Math.PI/(6*(R.length-1)),r=Math.sqrt(3)*s/(2*Math.cos(t))*R[j];for(let k=0;k<6;k++)for(let u of [-1,1]){let a=k*Math.PI/3+u*t;points.push([r*Math.cos(a),r*Math.sin(a)])}}return hull(points)}
function objective(s,R){let P=polygon(s,R),d=Math.sqrt(3)*s,min=Infinity;for(let [x,y] of P){let z=diskArea(P,x-d,y);min=Math.min(min,z)}return {min,poly:P}}
function run(){let old=[];for(let j=0;j<=6;j++){let t=j*Math.PI/36,s=.307,r=.297,x=Math.cos(t),y=Math.sin(t),rad=Math.min(Math.sqrt(3)*s/(2*x),2*r/(Math.sqrt(3)*x+y));old.push(rad/(Math.sqrt(3)*s/(2*x)))}
 let initial=objective(.307,old),best={s:.307,R:old,min:initial.min},seed=137;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/2**32};
 let n=0;for(let level=0;level<7;level++){let st=.004*0.65**level,sr=.025*.65**level;for(let iter=0;iter<200;iter++){let s=best.s+(rand()*2-1)*st,R=best.R.slice(),k=Math.floor(rand()*R.length);if(rand()<.7)R[k]=Math.max(.8,Math.min(1,R[k]+(rand()*2-1)*sr));else for(let j=0;j<R.length;j++)R[j]=Math.max(.8,Math.min(1,R[j]+(rand()*2-1)*sr));let o=objective(s,R);n++;if(o.min>best.min){best={s,R,min:o.min}}}}
 return {initial:initial.min,best,poly:polygon(best.s,best.R),evaluations:n}
}
