
function periodicNumeric(L,U,w,g,kernel){
 const R=kernel.length-1,p=r=>r===0?.5:r%2===0?0:Math.sin(Math.PI*r/2)/(L*Math.sin(Math.PI*r/L)),C=r=>r===0?.5:-2*p(Math.abs(r))**2,K=4*p(1);
 function calc(a){let A=r=>Math.abs(r)<=R?a[Math.abs(r)]:0,z=0,ph=0,lin=0;for(let r=-R;r<=R+1;r++)z+=(A(r)-A(r-1))**2;for(let r=-R;r<=R;r++){lin+=A(r)*C(r);for(let s=-R;s<=R;s++)ph+=A(r)*A(s)*C(r-s)}return L*(-K*Math.exp(-z/2)+w*ph-2*g*lin+U/4-g*g/w)}
 let lo=0,hi=g/w;for(let i=0;i<100;i++){let a=(2*lo+hi)/3,b=(lo+2*hi)/3,q=Array(R+1).fill(0),z=q.slice();q[0]=a;z[0]=b;if(calc(q)<calc(z))hi=b;else lo=a}let local=Array(R+1).fill(0);local[0]=(lo+hi)/2;let a=kernel.slice(),v=calc(a),trace=[];for(let t=0;t<250;t++){let grad=a.map((_,i)=>{let q=a.slice();q[i]+=1e-5;let up=calc(q);q[i]-=2e-5;return(up-calc(q))/2e-5}),step=.0005,ok=false;for(let k=0;k<20;k++){let q=a.map((x,i)=>x-step*grad[i]),e=calc(q);if(e<v){a=q;v=e;ok=true;break}step/=2}if(t%25===0)trace.push({t,E:v});if(!ok)break}return{L,U,w,g,local,localE:calc(local),transfer:kernel,transferE:calc(kernel),retune:a,retuneE:v,trace,uniform:calc(Array(R+1).fill(0))}
}
function transferKernel(A,R=8){let out=[];for(let d=0;d<=R;d++){let z=0n,n=0n;for(let i=8;i<24;i++){z+=BigInt(A[i][i+d]);n++;if(d){z+=BigInt(A[i][i-d]);n++}}let sign=z<0n?-1n:1n,a=z<0n?-z:z;out.push(Number(sign*((2n*a+n)/(2n*n))))}return out}
function scaleKernel(q,num,den){return q.map(v=>{let z=BigInt(v)*num,s=z<0n?-1n:1n,a=z<0n?-z:z;return Number(s*((2n*a+den)/(2n*den)))})}
