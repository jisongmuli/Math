// 小规模根片探索；独立编写。命令 node 05a-根片小表探索.js
// 不依赖第三方程序。X[S] 为某根片用子表 S 时最小有符号漏高，
// 截断在 1+补表最高半径。负值 -1-z 表示全付且在根外溢 z。
// 记号 x 代表单点；() 代表上加一条父边；+ 代表根点粘合。
// 与同轮根片对偶席的 02 中定义相同。只存逐坐标最大行。
// 成本上限达成时 complete 不会被置真，不可当作超出边界的证书。
function run(r,max=30,limit=1e5){let t=1<<r.length,s=Array(t).fill(0).map((_,i)=>{let a=[]; for(let j=i;j;j=(j-1)&i) a.push(j);a.push(0);return a;}),c=Array(t).fill(0).map((_,i)=>1+Math.max(-1,...r.filter((_,j)=>!(i&(1<<j))))),R=c[0],D=[[],[{X:c.map((_,i)=>i? -1-Math.max(...r.filter((_,j)=>i&(1<<j))):0),p:'x'}]],out={},cost=0;
function join(x,y){return (x+y<0?Math.min:Math.max)(x,y)}
function merge(A,B){let X=A.X,Y=B.X;return c.map((C,i)=> {let b=C;for(let z of s[i])b=Math.min(b,join(X[z],Y[i^z]));return b;})}
function raise(A){let X=A.X;return c.map((C,i)=>{let b=Math.min(C,1+X[i]);for(let j=0;j<r.length;j++)if(i&(1<<j))b=Math.min(b,join(-r[j]-1,1+X[i^(1<<j)]));return b})}
function maximize(a,X,p){for(let o of a)if(o.X.every((v,j)=>v>=X[j]))return;for(let j=a.length;j-->0;)if(a[j].X.every((v,i)=>v<=X[i]))a.splice(j,1);a.push({X,p});}
for(let n=2;n<=max;n++){let d=[],e=[];for(let p of D[n-1])maximize(e,raise(p),'('+p.p+')');d=e.slice();for(let a=2;a<=(n+1)/2;a++)for(let P of D[a])for(let Q of D[n+1-a]){if(cost++>limit)return {r,n,cost,out,complete:false};maximize(d,merge(P,Q),P.p+'+'+Q.p)}D.push(d);for(let i=1;i<t;i++)if(!out[i]&&d.some(o=>o.X[i]>=0))out[i]={S:r.filter((_,j)=>i&(1<<j)),n,p:d.find(o=>o.X[i]>=0).p}; if(out[t-1])break;}return {r,cost,out,complete:!!out[t-1],front:D.map(x=>x.length)} }
for (const r of [[0,1,3,4],[0,1,4,5],[0,1,4,6],[0,1,5,8],[0,1,6,10],[0,2,5,7],[0,2,6,9],[0,3,7,10]]) {
 const w=r.reduce((s,a)=>s+2*a+1,0), result=run(r,w+1,250000);
 console.log(JSON.stringify({r,w,cost:result.cost,complete:result.complete,positive:result.out[14],all:result.out[15]}));
}
for(let d=1;d<=4;++d) for(let a=0;a<=d;++a) {
 const r=[a,a+d,a+2*d], w=6*(a+d)+3, result=run(r,w+1,100000);
 console.log(JSON.stringify({r,w,cost:result.cost,complete:result.complete,all:result.out[7]}));
}
