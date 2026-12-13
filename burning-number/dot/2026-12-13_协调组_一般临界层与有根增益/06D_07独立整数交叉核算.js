/* 07 的第二份整数区间交叉检查（独立重写）。Node.js 可直接运行。
 * 仅验证 07 中给出的 (7)—(13) 的数值矛盾，不验证几何逻辑；
 * 默认参数固定为原稿 c=.617, k>=10000。不要据参数试验直接外推正文。
 * L=10^7：一次量须放大 L，二次量须放大 L^2。
 * 各叶的最小余量单位为 L^(-2)；所有乘积都远低于 2^53。
 * 每次除法同时复查商向所需方向舍入，若数值不安全即抛异常。
 * 与 07 原程序不同：s/q 六分；把固定 nu*D 一并放入逐变量凹式
 * 取八角最小值；x(c-x) 在 [.362,.617] 递减，故左端值为上界；
 * (13) 直接用 lambda；x+eta>=.71 的全盒已由正文 4 排除。
 */
function audit617(C=6170000,maxK=10000,RAT=6){
const L=10000000,E=Math.ceil(L/maxK), J=L/40;
const B0=[3620000,C,0,C-3620000,0,2800000,0];
const stack=[B0], stats={boxes:0,base:0,full:0,empty:0,nodes:0,margin:1e16,depth:0};
function ceil(n,d){if(d<=0||!Number.isSafeInteger(n))throw new Error("div");let t=Math.ceil(n/d);if(t*d<n||(t-1)*d>=n)throw new Error("div-round");return t}
function floor(n,d){return -ceil(-n,d)}
while(stack.length){
 let [x,X,q,Q,y,Y,depth]=stack.pop();stats.boxes++;stats.depth=Math.max(stats.depth,depth);
 if(x+y>=7100000||q>X-3620000){stats.empty++;continue}
 let w=Math.max(0,L-2*X),nu=Math.max(0,2*x-2*Q-L-Y),f=1e16,dlo=x-2*Q-Y;
 for(const a of [x,X])for(const b of [q,Q])for(const c of [y,Y]){
    let d=a-2*b-c;
    f=Math.min(f,a*(L-C-a)+2*b*(3*a-L-2*b)+2*c*d + b*w + nu*d)
 }
 // corner includes nu*d, affine in each variable
 if(f>2*L*E){stats.base++;stats.margin=Math.min(stats.margin,f-2*L*E);continue}
 if(dlo>=0&&X+Y<=6600000-2*E){
  const bb=2*L-X-Y,fixed= (C+E)*L - Math.max(0,y*(x-Q-Y-E));
  let ok=true,minF=1e16;
  for(let r=0;r<RAT;r++){
   let sl=floor(r*q,RAT),su=ceil((r+1)*Q,RAT),coef=x-Y-E-su;
   let bonus=Math.max(0,q*(L-2*X)+sl*(2*q-sl))-q*w;
   let z0=Math.max(0,coef-ceil(fixed,bb-2*E));
   let F=f+bonus+Math.max(0,dlo-nu)*z0;
   for(let h=J;h<=12*J;h+=J){
      let G=Math.max(0,coef-ceil(fixed,bb-h-2*E));
      let rate=Math.min(3400000,bb-L-h), v=Nref(0);
      if(rate>w)v=Math.min(v,Nref(w));
      function Nref(g){
        const raw=x*(C-x)+2*E*L-(y+z0)*(bb-L)-g*(coef-z0);
        return Y+su+z0+ceil(Math.max(0,raw),rate-g)
      }
      let z=Math.max(G,coef-ceil(fixed+h*v,bb-E)); F+=J*z
   }
   if(F<=2*L*E){ok=false;break}
   minF=Math.min(minF,F)
  }
  if(ok){stats.full++;stats.margin=Math.min(stats.margin,minF-2*L*E);continue}
 }
 stats.nodes++;
 let lengths=[X-x,Q-q,Y-y], at=2*lengths.indexOf(Math.max(...lengths));
 let b=[x,X,q,Q,y,Y,depth+1], z=b.slice();
 if(b[at+1]-b[at]<2){return {fail:b,stats}}
 b[at+1]=Math.floor((b[at]+b[at+1])/2);z[at]=b[at+1];stack.push(b,z)
}
return stats
}
const data=audit617();
if(data.fail)throw new Error("闭盒未过: "+JSON.stringify(data));
console.log(JSON.stringify(data,null,2));
