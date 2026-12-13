"use strict";
/*
04_05 检验：直接用实际槽序求补票的最坏需求。只验离散配号，
不生成树，也不是森林定理或燃烧数猜想的穷举证明。
运行：node 04_05_离散配号核验.js
*/
const cap=32;
let plans=0,windows=0,demands=0,ordinary=0,first=0;
function assert(c,x){if(!c)throw Error(JSON.stringify(x));}
function check(pk){
  plans++;
  let high=[],low=[],L=0,gain=[],owner=[];
  for(const [a,b] of pk){
    let v=gain.length;gain.push(a);
    for(let h=0;h<b;h++){high.push(L+a+h);low.push(L+h);owner.push(v);}
    L+=a+b;
  }
  const B=low.length;
  for(let u=0;u<B;u++){
    const suffix=gain.slice(owner[B-1-u]).reduce((x,y)=>x+y,0);
    for(let i=0;i<B;i++){
      const j=Math.min(i+u+1,B-1);
      const c=gain.slice(owner[i],owner[j]+1).reduce((x,y)=>x+y,0);
      assert(c<=2*suffix,{pk,u,i,j,c,suffix});windows++;
    }
  }
  for(let x=0;x<B;x++){
    // 全部量减去 t。末尾普通件 N 取零，使 h 最小，即需求最大。
    const s=high[x]-1;
    for(let v=0;v<B-x;v++){
      const j=low[B-1-v], h=L-1-j;
      const need=s-1-2*h;
      const give=(v<x)?low[x-1-v]:-1-2*(v-x);
      assert(need<=give,{pk,x,v,need,give});
      if(v<x) first++;
      demands++;
    }
  }
  // 按普通低槽倒序，检其最大所需额 q−t≤−2−2u。
  let A=new Set(low),u=0;
  for(let j=L-1;j>=0;j--)if(!A.has(j)){
    assert(-2-2*(L-1-j)<=-2-2*u,{pk,j,u});
    u++;ordinary++;
  }
}
function visit(d,n,left,remain,mx,ps){
  if(left===0){
    let gs=ps.map((b,i)=>[Math.min(d,n-i*d),b]);
    if(gs.at(-1)[0]<d)gs.unshift(gs.pop());
    for(let e=0;e<=remain;e++)check(e?[[0,e],...gs]:gs);
    return;
  }
  for(let b=1;b<=Math.min(mx,remain-left+1);b++)
    visit(d,n,left-1,remain-b,b,ps.concat([b]));
}
for(let n=1;n<cap;n++)for(let d=1;d<=n;d++)
  visit(d,n,Math.ceil(n/d),cap-n,cap,[]);
const result=JSON.stringify({cap,plans,windows,demands,first,ordinary,errors:0});
console.log(result);