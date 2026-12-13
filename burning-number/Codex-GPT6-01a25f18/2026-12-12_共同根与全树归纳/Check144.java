import java.util.Arrays;

/** Direct 12-ball audit on the trivalent class from 05, at order 144.
 * Only radius orders are searched. Every success means that the ordered
 * greedy centers covered every target. Unfinished searches throw an error.
 */
public final class Check144 {
    static final int K=12, ALL=(1<<K)-1;
    final int[] parent;
    final int m;
    final int[] len,depth;
    final int[][] fork;
    final int[][] lo=new int[13][12], hi=new int[13][12];
    final int[] order=new int[K];
    final String name;
    long count, calls, worst, leaves, trials;
    Check144(String name,int... par) {
        this.name=name; parent=par; m=par.length-1;
        len=new int[m+1]; depth=new int[m+1]; fork=new int[m+1][m+1];
        for(int i=0;i<=m;i++)for(int j=0;j<=m;j++) {
            int a=i,b=j;
            while(a!=b){if(a>b)a=par[a];else b=par[b];}
            fork[i][j]=a;
        }
    }

    // The root is vertex 0. Each edge consists of all its depths except
    // its upper endpoint. That endpoint is represented on its parent edge.
    // Arrays at level level store the still uncovered depth intervals.
    boolean cover(int level,int mask) {
        calls++;
        int target=-1, far=-1;
        int[] a=lo[level], b=hi[level];
        for(int i=m;i>=0;i--)if(a[i]<=b[i] && b[i]>far){target=i;far=b[i];}
        if(target<0)return true;
        if(mask==0 || trials++>=2000000)return false;
        int[] c=lo[level+1], d=hi[level+1], rows=fork[target];
        for(int available=mask;available!=0;) {
            int r=31-Integer.numberOfLeadingZeros(available);
            available^=1<<r;
            int threshold=far-2*r;
            order[level]=r;
            for(int i=0;i<=m;i++){
                c[i]=a[i];d[i]=b[i];
                if(a[i]>b[i])continue;
                int v=rows[i];
                if(v==i) {
                    // Ancestor edge, including the target edge: d(x,y)=far-depth(y).
                    if(b[i]>=threshold)d[i]=threshold-1;
                } else if(v!=target) {
                    // Other branch: d(x,y)=far+depth(y)-2*depth(v).
                    int cut=2*depth[v]-threshold;
                    if(a[i]<=cut)c[i]=cut+1;
                }
                // A proper descendant of the target edge has no remaining
                // target, because all its points have strictly larger depth.
            }
            if(cover(level+1,mask^(1<<r)))return true;
        }
        return false;
    }

    // Try the order from the previous adjacent length vector first, then
    // deterministic shuffled orders. Always recompute the uncovered intervals.
    final int[] last={11,10,9,8,7,6,5,4,3,2,1,0};
    final java.util.Random random=new java.util.Random(144);
    long replayCount, fallbackCount;
    boolean tryOrder() {
        replayCount++;
        for(int step=0;step<K;step++){
            int picked=-1,far=-1;
            for(int i=m;i>=0;i--)if(lo[0][i]<=hi[0][i] && hi[0][i]>far){picked=i;far=hi[0][i];}
            if(picked<0)return true;
            int threshold=far-2*last[step];
            for(int i=0;i<=m;i++) {
                int v=fork[picked][i];
                if(v==i)hi[0][i]=Math.min(hi[0][i],threshold-1);
                else if(v!=picked)lo[0][i]=Math.max(lo[0][i],2*depth[v]-threshold+1);
            }
        }
        for(int i=0;i<=m;i++)if(lo[0][i]<=hi[0][i])return false;
        return true;
    }
    void setup() {
        lo[0][0]=hi[0][0]=0;
        for(int i=1;i<=m;i++){lo[0][i]=depth[parent[i]]+1;hi[0][i]=depth[i];}
    }
    void check() {
        for(int i=1;i<=m;i++) {
            depth[i]=depth[parent[i]]+len[i];
            lo[0][i]=depth[parent[i]]+1;
            hi[0][i]=depth[i];
        }
        for(int round=0;round<96;round++){
            if(round>0)for(int q=11;q>0;q--){
                int a=random.nextInt(q+1),v=last[q]; last[q]=last[a];last[a]=v;
            }
            setup();
            if(tryOrder()){count++;return;}
        }
        fallbackCount++;
        setup();
        trials=0;
        if(!cover(0,ALL))throw new AssertionError("UNPROVED "+name+Arrays.toString(len));
        count++;
        worst=Math.max(trials,worst);
    }
    // First count all ordered length assignments, then use only
    // the obvious symmetries interchanging two pendant edges at one hub.
    final int[] childCount=new int[12];
    void generate(int i,int left,boolean canonical) {
        if(i>m) {
            if(left!=0)throw new AssertionError();
            if(canonical)check();else leaves++;
            return;
        }
        int start=Math.max(12,left-20*(m-i)),end=Math.min(20,left-12*(m-i));
        if(canonical && i>=2 && parent[i]==parent[i-1] &&
                childCount[i]==0 && childCount[i-1]==0)start=Math.max(start,len[i-1]);
        for(int n=start;n<=end;n++){
            len[i]=n;
            generate(i+1,left-n,canonical);
        }
    }
    void run() {
        for(int i=1;i<=m;i++)childCount[parent[i]]++;
        for(int i=0;i<=m;i++) {
            int degree=childCount[i]+(i==0?0:1);
            if(degree!=1 && degree!=3)throw new AssertionError("degree");
        }
        generate(1,143,false);
        generate(1,143,true);
        System.out.println(name+" parent="+Arrays.toString(parent)+" ordered="+leaves+
                " canonical="+count+" calls="+calls+" worstTrials="+worst+" replays="+replayCount+" fallback="+fallbackCount);
    }
    public static void main(String[] args) {
        new Check144("P4",-1,0,1,2,0,0,1,2,3,3).run();
        new Check144("K13",-1,0,0,0,1,1,2,2,3,3).run();
        new Check144("P5",-1,0,1,2,3,0,0,1,2,3,4,4).run();
        new Check144("T5",-1,0,0,0,3,1,1,2,2,3,4,4).run();
        System.out.println("PASS");
    }
}
