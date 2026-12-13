import java.util.*;

// h nonempty original rows, m=K-h ordinary blocks or missing blocks.
// Use the h largest high labels on the h rows. After subtracting m,
// every positive residual ticket costs its price at h plus 2m.
public final class VerifySparse {
    final int K,h,m,B,cap;
    static int minimum = 0;
    static boolean useZero=false;
    final List<Row> types = new ArrayList<>();
    final Row[] order;
    final int[] loads;
    final int[] reducible = new int[65];
    long tables,calls,refined,leaves;
    int discount=0;
    boolean exactSmall(int j,int high,int cash){
        if(j==0){
            ++leaves;
            useZero=Boolean.getBoolean("rescue");
            boolean passed=assign(0,0);
            useZero=false;
            return passed;
        }
        // A block of size at least minimum can require radius floor(size/2).
        // Above h-1 all thresholds are automatic, so truncate there.
        for(int top=Math.min(high,(cash+minimum)/2);top>= (minimum>0?0:-1);--top){
            int cost=top<0?0:Math.max(0,Math.max(1,2*top)-minimum);
            if(cost>cash)continue;
            for(int d=0;d<=top;++d)++loads[d];
            boolean ok=exactSmall(j-1,top,cash-cost);
            for(int d=0;d<=top;++d)--loads[d];
            if(!ok)return false;
            if(cash==0)break;
        }
        return true;
    }
    void refine(int cash){
        ++refined;
        int mask=0;
        for(int i=0;i<h;++i)if(order[i].items.length>0)mask|=1<<i;
        for(int pay=mask;;pay=(pay-1)&mask){
            int rem=cash-Integer.bitCount(pay);
            if(rem>=0){
                discount=mask^pay;
                Arrays.fill(loads,0);
                if(!exactSmall(m,h-1,rem))
                    throw new AssertionError("K="+K+" h="+h+" cash="+cash+" pay="+pay+" "+Arrays.toString(order));
            }
            if(pay==0)break;
        }
        discount=0;
    }
    int[] start;
    final class Row {
        final int fee;
        final int[] items;
        Row(int fee,int[] items){this.fee=fee;this.items=items;}
        public String toString(){return Arrays.toString(items);}
    }
    VerifySparse(int K,int h){
        this.K=K;this.h=h;m=K-h;B=K+m;cap=2*K*K+(2*K-minimum)*m;
        order=new Row[h];loads=new int[h];
    }
    void generate(int cost,int[] items){
        if(cost+2*(h-1)>cap)return;
        types.add(new Row(cost,items));
        for(int x=items.length==0?1:items[items.length-1];x<h;++x){
            int price=items.length==0?2*(m+x):cost+K+m+x;
            if(price+2*(h-1)>cap)break;
            int[] sub=Arrays.copyOf(items,items.length+1);
            sub[items.length]=x;
            generate(price,sub);
        }
    }
    boolean assign(int pos,int used){
        ++calls;
        if(pos==h-1){
            int missing=0;
            for(int d=1;d<h;++d)if(loads[d]>B-d){
                if(!useZero || missing!=0 || loads[0]>=B || d==1 ||
                        loads[d]>B-d+1 || reducible[d]==0)return false;
                missing=d;
            }
            return true;
        }
        int bit=1;
        for(int i=0;i<h;++i,bit<<=1){
            if((used&bit)!=0)continue;
            if(discount==0 && i>0 && order[i]==order[i-1] && (used&(bit>>1))==0)continue;
            boolean ok=true;
            int reduction=(discount&bit)==0?0:1;
            int[] a=order[i].items;
            for(int j=0;j<a.length;++j)if(a[j]>pos)
                for(int d=0;d<=a[j]-pos-(j==0?reduction:0);++d)
                    if(++loads[d]>B-d+(useZero && d>=2?1:0))ok=false;
            if(ok){
                if(useZero)for(int j=reduction;j<a.length;++j)if(a[j]>pos)++reducible[a[j]-pos];
                ok=assign(pos+1,used|bit);
                if(useZero)for(int j=reduction;j<a.length;++j)if(a[j]>pos)--reducible[a[j]-pos];
            }
            for(int j=0;j<a.length;++j)if(a[j]>pos)
                for(int d=0;d<=a[j]-pos-(j==0?reduction:0);++d)--loads[d];
            if(ok)return true;
        }
        return false;
    }
    void visit(int left,int cash,int lo){
        if(left==0){
            ++tables;
            for(int d=0;d<h;++d)loads[d]=Math.min(m,(cash+minimum*m)/Math.max(1,2*d));
            if(!assign(0,0)){
                refine(cash);
            }
            return;
        }
        int stop=start[cash/left+1];
        for(int i=lo;i<stop;++i){
            order[h-left]=types.get(i);
            visit(left-1,cash-types.get(i).fee,i);
        }
    }
    void run(){
        generate(2,new int[0]);
        types.sort(Comparator.comparingInt(r->r.fee));
        start=new int[cap+2];int i=0;
        for(int f=0;f<start.length;++f){
            while(i<types.size() && types.get(i).fee<f)++i;
            start[f]=i;
        }
        visit(h,cap,0);
        System.out.println("PASS K="+K+" h="+h+" types="+types.size()+" tables="+tables+" refined="+refined+" exact="+leaves+" calls="+calls);
    }
    public static void main(String[] args){
        minimum=Integer.getInteger("minimum",0);
        System.out.println("minimum="+minimum);
        for(String v:args){
            int K=Integer.parseInt(v);
            for(int h=1;h<K;++h)new VerifySparse(K,h).run();
        }
    }
}
