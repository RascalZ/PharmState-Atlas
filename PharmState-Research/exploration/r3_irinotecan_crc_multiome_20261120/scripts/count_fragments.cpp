// Stream public BGZF/GZIP fragment rows. Cell and peak ordinals are zero-based.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <zlib.h>

using U32 = uint32_t;
using U64 = uint64_t;
using View = std::string_view;

struct Interval { U32 start, end, value; };
struct Chrom {
    U32 length = 0;
    std::vector<Interval> peaks, center, flank;
    std::size_t advanced = 0;
};
struct Nucleus {
    U64 fragments=0, in_peaks=0, assignments=0, multi_peak=0, chrM=0, duplicates=0;
    U64 nuc_free=0, mono=0, center=0, flank=0, read_support=0;
};
static_assert(sizeof(std::array<U32,3>)==12);

U32 unsigned_field(View x) {
    U32 n=0;
    auto r=std::from_chars(x.data(),x.data()+x.size(),n);
    if (r.ec!=std::errc() || r.ptr!=x.data()+x.size())
        throw std::runtime_error("Invalid unsigned 10x fragment field");
    return n;
}

std::array<View,5> fields(View text) {
    std::array<View,5> out{};
    std::size_t from=0;
    for (std::size_t s=0;s<out.size();++s) {
        auto to=text.find('\t',from);
        if ((s+1==out.size())!=(to==View::npos))
            throw std::runtime_error("Expected exactly five fragment fields");
        out[s]=text.substr(from,to==View::npos?to:to-from);
        from=to+1;
    }
    return out;
}

bool standard(const std::string& chr) {
    if (chr=="chrX" || chr=="chrY" || chr=="chrM") return true;
    if (chr.size()<4 || chr.size()>5 || chr.compare(0,3,"chr")!=0 || chr[3]=='0') return false;
    int a=0;
    auto r=std::from_chars(chr.data()+3,chr.data()+chr.size(),a);
    return r.ec==std::errc() && r.ptr==chr.data()+chr.size() && a>=1 && a<=22;
}

void validate_sorted(const std::vector<Interval>& x,U32 max) {
    U32 last=0;
    for (const auto& z:x) {
        if (z.start<last || z.end<=z.start || z.end>max)
            throw std::runtime_error("Intervals outside genome, overlapping or unsorted");
        last=z.end;
    }
}

U32 coverage_at(const std::vector<Interval>& x,U32 pos) {
    auto it=std::upper_bound(x.begin(),x.end(),pos,[](U32 p,const Interval& r){return p<r.start;});
    if (it==x.begin()) return 0;
    --it;
    return pos<it->end?it->value:0;
}

class Count {
public:
    Count(const char* peak_path,const char* cs,const char* tss,const char* barcode,const std::string& prefix)
        : counts_(prefix+"_triplets.bin",std::ios::binary), audit_(prefix+"_overlap_audit.tsv"),
          qc_name_(prefix+"_nuclei.tsv"), totals_name_(prefix+"_summary.tsv") {
        if (!counts_ || !audit_) throw std::runtime_error("Could not open counter outputs");
        std::ifstream chrom_file(cs), peak_file(peak_path), tss_file(tss), barcodes_file(barcode);
        if (!chrom_file || !peak_file || !tss_file || !barcodes_file)
            throw std::runtime_error("Could not open a counter input");
        std::string chr,v;
        U32 a,b,i;
        while (chrom_file>>chr>>a) if (standard(chr)) chr_[chr].length=a;
        if (chr_.size()!=25) throw std::runtime_error("Expected 25 standard chromosome lengths");
        while (peak_file>>chr>>a>>b>>i) {
            if (i!=npeaks_+1) throw std::runtime_error("Peak IDs must be consecutive");
            chr_.at(chr).peaks.push_back(Interval{a,b,npeaks_++});
        }
        char kind;
        while (tss_file>>chr>>a>>b>>kind>>i) {
            if ((kind!='C' && kind!='F') || !i) throw std::runtime_error("Invalid TSS overlay");
            auto& range=chr_.at(chr);
            (kind=='C'?range.center:range.flank).push_back(Interval{a,b,i});
        }
        for (auto& [name,ch]:chr_) {
            validate_sorted(ch.peaks,ch.length);
            validate_sorted(ch.center,ch.length);
            validate_sorted(ch.flank,ch.length);
        }
        while (barcodes_file>>v) barcodes_.push_back(v);
        for (U32 j=0;j<barcodes_.size();++j) {
            if (!cell_.emplace(barcodes_[j],j).second) throw std::runtime_error("Duplicate native H5 barcode");
        }
        if (cell_.empty() || !npeaks_) throw std::runtime_error("Empty peaks or barcode axis");
        sinks_.resize(npeaks_);
        qc_.resize(cell_.size());
        audit_<<"fragment_row\tchrom\tstart0\tend\tbarcode\tread_support\tn_peaks\tfirst_peak_id\n";
    }

    void row(View line) {
        if (line.empty() || line.front()=='#') return;
        if (line.back()=='\r') line.remove_suffix(1);
        const auto f=fields(line);
        ++records_;
        if (current_chr_!=f[0]) {
            if (active_) end_chromosome();
            current_chr_=std::string(f[0]);
            const auto at=chr_.find(current_chr_);
            active_=at==chr_.end()?nullptr:&at->second;
            if (done_.count(current_chr_)) throw std::runtime_error("Fragment chromosome repeats out of order");
            done_.insert(current_chr_);
            have_start_=false;
            dedup_.clear();
        }
        const auto found=cell_.find(f[3]);
        if (found==cell_.end()) return;
        ++matched_all_;
        if (!active_) {
            ++matched_nonstandard_;
            return;
        }
        U32 a=unsigned_field(f[1]), b=unsigned_field(f[2]), copies=unsigned_field(f[4]);
        if (b<=a || b>active_->length || !copies)
            throw std::runtime_error("Matched fragment outside standard chromosome or nonpositive read support");
        if (have_start_ && a<last_start_) throw std::runtime_error("Fragments not sorted by start");
        if (!have_start_ || a!=last_start_) {
            dedup_.clear();
            last_start_=a;
            have_start_=true;
        }
        U32 j=found->second;
        Nucleus& n=qc_[j];
        if (!dedup_.insert((U64(b)<<32)|j).second) {
            ++n.duplicates;
            return;
        }
        ++n.fragments;
        n.read_support+=copies;
        if (current_chr_=="chrM") ++n.chrM;
        const auto width=b-a;
        if (width<147) ++n.nuc_free;
        else if (width<294) ++n.mono;
        const auto& peaks=active_->peaks;
        auto& i=active_->advanced;
        while (i<peaks.size() && peaks[i].end<=a) flush(peaks[i++].value);
        std::size_t k=i;
        while (k<peaks.size() && peaks[k].start<b) {
            sinks_[peaks[k].value].push_back(j);
            ++k;
        }
        const auto overlap=k-i;
        if (overlap) {
            ++n.in_peaks;
            n.assignments+=overlap;
            if (overlap>1) ++n.multi_peak;
        }
        n.center+=coverage_at(active_->center,a)+coverage_at(active_->center,b-1);
        n.flank+=coverage_at(active_->flank,a)+coverage_at(active_->flank,b-1);
        // The accepted prefix contains both hits and misses where available.
        auto category=std::min(overlap,std::size_t(2));
        if (records_<=5000000 && audit_n_[category]<250) {
            ++audit_n_[category];
            audit_<<records_<<'\t'<<current_chr_<<'\t'<<a<<'\t'<<b<<'\t'<<f[3]<<'\t'<<copies
                  <<'\t'<<overlap<<'\t'<<(overlap?peaks[i].value+1:0)<<'\n';
        }
    }

    void finish(U64 bytes,uLong crc) {
        if (active_) end_chromosome();
        counts_.close();
        audit_.close();
        if (!counts_ || !audit_) throw std::runtime_error("Count or audit file write error");
        std::ofstream cell_stats(qc_name_), totals(totals_name_);
        cell_stats<<"barcode\tusable_fragments\tin_peak_unique_fragments\tpeak_assignments\t"
                   <<"multi_peak_fragments\tchrM_fragments\tduplicate_rows\tnfr\tmono\t"
                   <<"tss_center\ttss_flank\tfragment_read_support_sum\n";
        U64 usable=0,assignments=0;
        for (std::size_t i=0;i<barcodes_.size();++i) {
            const auto& x=qc_[i];
            cell_stats<<barcodes_[i]<<'\t'<<x.fragments<<'\t'<<x.in_peaks<<'\t'<<x.assignments
                      <<'\t'<<x.multi_peak<<'\t'<<x.chrM<<'\t'<<x.duplicates<<'\t'<<x.nuc_free
                      <<'\t'<<x.mono<<'\t'<<x.center<<'\t'<<x.flank<<'\t'<<x.read_support<<'\n';
            usable+=x.fragments;
            assignments+=x.assignments;
        }
        totals<<"total_records\tmatched_records_all_contigs\tmatched_nonstandard\tstandard_unique_usable\t"
              <<"peak_assignments\tpeaks\tbarcodes\tnnz\tdecoded_bytes\tdecoded_crc32\n"
              <<records_<<'\t'<<matched_all_<<'\t'<<matched_nonstandard_<<'\t'<<usable<<'\t'
              <<assignments<<'\t'<<npeaks_<<'\t'<<barcodes_.size()<<'\t'<<nnz_<<'\t'<<bytes<<'\t'<<crc<<'\n';
        if (!cell_stats || !totals) throw std::runtime_error("Counter summary write error");
    }

private:
    void end_chromosome() {
        while(active_->advanced<active_->peaks.size()) flush(active_->peaks[active_->advanced++].value);
    }
    void flush(U32 peak) {
        auto& list=sinks_[peak];
        if (list.empty()) return;
        std::sort(list.begin(),list.end());
        for (auto i=list.begin();i!=list.end();) {
            auto j=std::upper_bound(i,list.end(),*i);
            std::array<U32,3> t{peak,*i,static_cast<U32>(j-i)};
            counts_.write(reinterpret_cast<const char*>(t.data()),sizeof(t));
            ++nnz_;
            i=j;
        }
        std::vector<U32>().swap(list);
    }
    std::unordered_map<std::string,Chrom> chr_;
    std::unordered_set<std::string> done_;
    std::unordered_set<U64> dedup_;
    std::vector<std::string> barcodes_;
    std::unordered_map<View,U32> cell_;
    std::vector<std::vector<U32>> sinks_;
    std::vector<Nucleus> qc_;
    Chrom* active_=nullptr;
    std::string current_chr_;
    bool have_start_=false;
    U32 last_start_=0,npeaks_=0;
    U64 records_=0,matched_all_=0,matched_nonstandard_=0,nnz_=0;
    std::array<U32,3> audit_n_{};
    std::ofstream counts_,audit_;
    std::string qc_name_,totals_name_;
};

int main(int argc,char** argv) {
    try {
        if (argc!=7) throw std::runtime_error("Usage: count_fragments.gz peaks.bed chr.sizes tss.tsv barcodes.txt output_prefix");
        Count tally(argv[2],argv[3],argv[4],argv[5],argv[6]);
        gzFile file=gzopen(argv[1],"rb");
        if (!file) throw std::runtime_error("Unable to open compressed fragment file");
        gzbuffer(file,4*1024*1024);
        std::vector<char> chunk(4*1024*1024);
        std::string carry;
        U64 bytes=0;
        uLong crc=crc32(0L,Z_NULL,0);
        int n;
        while ((n=gzread(file,chunk.data(),static_cast<unsigned>(chunk.size())))>0) {
            bytes+=static_cast<U64>(n);
            crc=crc32(crc,reinterpret_cast<const Bytef*>(chunk.data()),static_cast<unsigned>(n));
            View data(chunk.data(),static_cast<std::size_t>(n));
            std::size_t start=0;
            for (auto stop=data.find('\n');stop!=View::npos;stop=data.find('\n',start)) {
                auto line=data.substr(start,stop-start);
                if (!carry.empty()) {
                    carry.append(line);
                    tally.row(carry);
                    carry.clear();
                } else tally.row(line);
                start=stop+1;
            }
            carry.append(data.substr(start));
            if (carry.size()>65536) throw std::runtime_error("Unexpected oversized fragment line");
        }
        int err=0;
        gzerror(file,&err);
        auto close=gzclose(file);
        if (n<0 || (err!=Z_OK && err!=Z_STREAM_END) || close!=Z_OK)
            throw std::runtime_error("Gzip integrity check failed");
        if (!carry.empty()) tally.row(carry);
        tally.finish(bytes,crc);
        std::cout<<"FRAGMENT_STREAM_OK "<<bytes<<" decoded bytes\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
