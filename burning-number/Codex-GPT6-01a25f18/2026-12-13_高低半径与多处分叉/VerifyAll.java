import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;

// Independent of abstract_search.py. Rows have no explicit length cap.
// Each row is generated starting with its most expensive (largest) item.
// Feasibility uses prefix counts, not greedy placement of individual low labels.
public final class VerifyAll {
    final int K, bound;
    final List<Row> rows = new ArrayList<>();
    final Row[] chosen;
    final int[] count;
    int[] begin;
    long cases, many, second, calls;

    final class Row {
        final int fee, length;
        final int[] freq;
        Row(int fee, int length, int[] frequency) {
            this.fee = fee;
            this.length = length;
            freq = frequency.clone();
        }
    }

    VerifyAll(int K) {
        this.K = K;
        this.bound = 2*K*K;
        chosen = new Row[K];
        count = new int[K+1];
    }

    void make(int fee, int length, int prev, int[] freq) {
        rows.add(new Row(fee,length,freq));
        for(int v=1; v<=prev; ++v) {
            // Add v as the new minimum. Old minimum now pays K+prev.
            int next = fee + 2*v + (length==0? 0 : K-prev);
            if(next > bound) break;
            ++freq[v];
            make(next, length+1, v, freq);
            --freq[v];
        }
    }

    boolean fits(int p, int used) {
        ++calls;
        if(p == K-1) return true; // last high radius triggers no item
        for(int i=0; i<K; ++i) {
            if((used & (1<<i)) != 0) continue;
            if(i>0 && chosen[i-1]==chosen[i] && (used & (1<<(i-1))) == 0) continue;
            Row row = chosen[i];
            int n=0, h=p+1;
            for(; h<K; ++h) {
                n += row.freq[K+p-h];
                count[h] += n;
                if(count[h] > h) break;
            }
            boolean ok = h==K && fits(p+1,used | (1<<i));
            int sum=0;
            for(int a=p+1;a<=h && a<K;++a) {
                sum += row.freq[K+p-a];
                count[a] -= sum;
            }
            if(ok) return true;
        }
        return false;
    }

    void visit(int slots, int cash, int last) {
        if(slots==0) {
            ++cases;
            if(cash==1) ++second;
            for(Row r: chosen) if(r.length>K) { ++many; break; }
            if(!fits(0,0)) {
                for(Row r: chosen) System.out.println(java.util.Arrays.toString(r.freq));
                throw new AssertionError("counterexample");
            }
            return;
        }
        // Rows in non-decreasing order of fee, fill the most expensive first.
        int minFee = (cash-1+slots-1)/slots;
        int max = Math.min(last,begin[cash+1]-1);
        for(int i=begin[Math.max(0,minFee)];i<=max;++i) {
            chosen[slots-1]=rows.get(i);
            visit(slots-1,cash-rows.get(i).fee,i);
        }
    }

    void run() {
        make(0,0,K-1,new int[K]);
        Collections.sort(rows,Comparator.comparingInt(r->r.fee));
        begin = new int[bound+2];
        int pos=0;
        for(int f=0; f<begin.length; ++f) {
            while(pos<rows.size() && rows.get(pos).fee<f) ++pos;
            begin[f]=pos;
        }
        visit(K,bound,rows.size()-1);
        System.out.println("PASS K="+K+" rows="+rows.size()+" boundary="+cases+
                " lower="+second+" long="+many+" bounded="+(cases-many)+" searchNodes="+calls);
    }

    public static void main(String[] args) {
        for(String k:args) new VerifyAll(Integer.parseInt(k)).run();
    }
}
