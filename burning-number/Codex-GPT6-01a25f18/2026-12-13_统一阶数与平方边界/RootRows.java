import java.util.*;
import java.io.*;

/** Exact rooted score rows. k=7 uses 4 bit ranks with a guard bit. */
public class RootRows {
    static int k, M;
    static int[][] split;
    static byte[] lower,top;
    static long visits;
    static final long GUARD=0x0842108421084210L; // check guard below
    static long guard=0;
    static int packs;
    static long[] pack(byte[] a) {
        long[] out = new long[packs];
        for(int i=0;i<M;i++) out[i/12]|=((long)(a[i]+k+1))<<(5*(i%12));
        return out;
    }
    static boolean le(long[] a,long[] b) {
        for(int i=packs-1;i>=0;--i)
            if((((b[i]|guard)-a[i])&guard)!=guard)return false;
        return true;
    }
    static final class Front {
        int n=0;
        long[][] mask=new long[32][];
        byte[][] rows=new byte[32][];
        void offer(byte[] row) {
            long[] code=pack(row);
            for(int i=0;i<n;i++)if(le(mask[i],code))return;
            for(int i=n-1;i>=0;i--)if(le(code,mask[i])) {
                n--; mask[i]=mask[n]; rows[i]=rows[n];
            }
            if(n==mask.length){rows=Arrays.copyOf(rows,2*n);mask=Arrays.copyOf(mask,2*n);}
            mask[n]=code;rows[n++]=row;
        }
        void write(DataOutputStream dst)throws IOException {
            dst.writeInt(n);for(int i=0;i<n;i++)dst.write(rows[i]);
        }
    }
    static byte[] attach(byte[] a,byte[] b) {
        ++visits;
        byte[] ret=new byte[M];
        for(int s=0;s<M;s++) {
            int best=lower[s];
            for(int t:split[s]) {
                int x=a[s^t],y=b[t]-1;
                int val=x+y>=-1?Math.max(x,y):Math.min(x,y);
                if(val>best){best=val;if(best==top[s])break;}
            }
            ret[s]=(byte)best;
        }
        return ret;
    }
    public static void main(String[] args)throws Exception{
        k=Integer.parseInt(args[0]); if(k>7)throw new IllegalArgumentException();
        M=1<<k;
        int limit=Integer.parseInt(args[1]);
        packs=(M+11)/12;
        for(int i=0;i<12;i++)guard|=16L<<(5*i);
        top=new byte[M]; lower=new byte[M];split=new int[M][];
        for(int s=0;s<M;s++){
            top[s]=(byte)(31-Integer.numberOfLeadingZeros(s));
            lower[s]=(byte)Math.min(-1,Integer.numberOfLeadingZeros(M-1-s)-33);
            split[s]=new int[1<<Integer.bitCount(s)];
            int i=1;
            for(int t=s;t>0;t=(t-1)&s)split[s][i++]=t;
        }
        long start=System.nanoTime();
        Front[] A=new Front[limit+1], B=new Front[limit+1];
        try(DataOutputStream dst=new DataOutputStream(new BufferedOutputStream(new FileOutputStream("k"+k+".rows")))){
            dst.writeInt(k); A[1]=new Front();A[1].offer(top);A[1].write(dst);
            for(int n=2;n<=limit;n++){
                int e=n-1;
                A[n]=new Front(); B[e]=new Front();
                for(int t=0;t<A[e].n;t++){
                    byte[] child=A[e].rows[t];
                    byte[] row=attach(top,child);
                    A[n].offer(row);
                    // Record child profiles with the stand-alone branch scores as keys.
                    // Equal stand-alone scores suffice for gluing at the common parent.
                    B[e].offer(row);
                }
                for(int j=1;2*j<=e;j++) {
                    Front f=A[n-j], g=B[j];
                    for(int x=0;x<f.n;x++)for(int y=0;y<g.n;y++){
                        // Common-root join, identical to attach without subtracting one.
                        byte[] lifted=g.rows[y].clone();
                        for(int i=0;i<M;i++)lifted[i]++;
                        A[n].offer(attach(f.rows[x],lifted));
                    }
                }
                A[n].write(dst);dst.flush();
                System.out.printf("%d %d %d %d %d%n",n,A[n].n,B[e].n,visits,(System.nanoTime()-start)/1000000);
            }
        }
    }
}
