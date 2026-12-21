#pragma once
#ifndef TSP_PROGRESS_INCLUDED
#define TSP_PROGRESS_INCLUDED
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif
#ifdef TSP_MPI
#include <mpi.h>
#endif
#include <cstdarg>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace tsp_detail {
inline void Stage(const char*label,const char*phase,const char*message) {
    std::printf("%s | %s %s\n",label,phase,message);std::fflush(stdout);
}
struct ParameterReport {
    const char*label;
    ParameterReport(const char*name,int kind,int mode,int ranks):label(name) {
        std::printf("\n%s +------------------------------------------------------------------\n%s | RUN PARAMETERS\n",label,label);
        Line("Field / outputs","%s",kind==0?"Gravity | all 20 components":kind==1?"Magnetics | all 10 components":kind==2?"Gravity | Vz only":"Magnetics | vector only");
        int threads=1;
#ifdef _OPENMP
        if(mode==1)threads=omp_get_max_threads();
#endif
        Line("Execution","%s | MPI ranks=%d | thread limit/rank=%d",mode==2?"MPI":mode==1?"OpenMP":"Serial",ranks,threads);
    }
    void Line(const char*key,const char*format,...) const {
        std::printf("%s | %-18s : ",label,key);va_list args;va_start(args,format);std::vprintf(format,args);va_end(args);std::putchar('\n');
    }
    void Range(const char*key,const double*data,std::size_t count,std::size_t stride=1) const {
        if(!count){Line(key,"n/a (empty)");return;}
        double lo=data[0],hi=lo;
        for(std::size_t k=1;k<count;++k){lo=std::min(lo,data[k*stride]);hi=std::max(hi,data[k*stride]);}
        Line(key,"%.12g .. %.12g",lo,hi);
    }
    void End() const {
        std::printf("%s +------------------------------------------------------------------\n",label);std::fflush(stdout);
    }
};

#ifdef TSP_MPI
inline void MPICheck(int error,const char*operation) {
    if(error==MPI_SUCCESS)return;
    char message[MPI_MAX_ERROR_STRING];int length=0;MPI_Error_string(error,message,&length);
    throw std::runtime_error(std::string(operation)+": "+std::string(message,length));
}
// A blocking barrier turns one missing rank into an unbounded wait. Guard the
// arrival with a timeout so a stall aborts the job instead of holding the nodes.
inline double SyncTimeout() {
    static const double seconds=[]() {const char*p=std::getenv("TSP_MPI_SYNC_TIMEOUT");return p?std::atof(p):1800.;}();
    return seconds;
}
inline void SyncBarrier(const char* where) {
    MPI_Request request;MPICheck(MPI_Ibarrier(MPI_COMM_WORLD,&request),where);
    const double limit=SyncTimeout(),started=MPI_Wtime();
    for(;;) {int complete=0;MPICheck(MPI_Test(&request,&complete,MPI_STATUS_IGNORE),where);
        if(complete)return;
        const double waited=MPI_Wtime()-started;
        if(limit>0&&waited>limit) {int rank=0;MPI_Comm_rank(MPI_COMM_WORLD,&rank);
            std::fprintf(stderr,"%s | rank %d: barrier not reached after %.0f s (TSP_MPI_SYNC_TIMEOUT=%.0f)\n",
                where,rank,waited,limit);std::fflush(stderr);MPI_Abort(MPI_COMM_WORLD,3);}}
}
inline std::pair<int,int> OwnedRange(int total,int rank,int ranks) {
    const int base=total/ranks,extra=total%ranks,begin=rank*base+std::min(rank,extra);
    return {begin,begin+base+(rank<extra)};
}
inline void RankSum(std::uint64_t*values,int count) {
    int rank=0,ranks=1;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&ranks);
    std::vector<int>counts(ranks,count),offsets(ranks);
    for(int r=0;r<ranks;++r)offsets[r]=r*count;
    std::vector<std::uint64_t>buffer(rank==0?std::size_t(count)*ranks:0);
    SyncBarrier("diagnostic barrier");
    MPICheck(MPI_Gatherv(values,count,MPI_UINT64_T,rank==0?buffer.data():nullptr,counts.data(),offsets.data(),MPI_UINT64_T,0,MPI_COMM_WORLD),"diagnostic Gatherv");
    if(rank==0)for(int k=0;k<count;++k){values[k]=0;for(int r=0;r<ranks;++r)values[k]+=buffer[r*count+k];}
    MPICheck(MPI_Bcast(values,count,MPI_UINT64_T,0,MPI_COMM_WORLD),"diagnostic Bcast");
}
class IndexedGather {
    int total_,local_,rank_=0,ranks_=1;
    const char*label_;
    std::vector<int>counts_,offsets_,order_;
    std::vector<double>buffer_;
  public:
    IndexedGather(int total,int begin,int end,const char*label,const int*indices=nullptr):total_(total),local_(end-begin),label_(label) {
        MPI_Comm_rank(MPI_COMM_WORLD,&rank_);MPI_Comm_size(MPI_COMM_WORLD,&ranks_);
        if(rank_==0)Stage(label_,"COMM","validating owned observation indices...");
        counts_.resize(ranks_);offsets_.resize(ranks_);
        MPICheck(MPI_Gather(&local_,1,MPI_INT,counts_.data(),1,MPI_INT,0,MPI_COMM_WORLD),"owned-count Gather");
        int valid=total>=0;
        if(rank_==0){std::int64_t count=0;
            for(int r=0;r<ranks_;++r){if(count>std::numeric_limits<int>::max()||counts_[r]<0)valid=0;
                offsets_[r]=count<=std::numeric_limits<int>::max()?int(count):0;count+=counts_[r];}
            if(count!=total)valid=0;}
        MPICheck(MPI_Bcast(&valid,1,MPI_INT,0,MPI_COMM_WORLD),"owned-count validity Bcast");
        if(!valid)throw std::runtime_error("MPI ownership does not cover all observations");
        std::vector<int>rows(local_);for(int k=0;k<local_;++k)rows[k]=indices?indices[begin+k]:begin+k;
        if(rank_==0)order_.resize(total_);buffer_.resize(total_);
        int dummy=0;
        MPICheck(MPI_Gatherv(rows.empty()?&dummy:rows.data(),local_,MPI_INT,
            rank_==0&&!order_.empty()?order_.data():&dummy,counts_.data(),offsets_.data(),MPI_INT,0,MPI_COMM_WORLD),"owned-index Gatherv");
        if(rank_==0){std::vector<unsigned char>seen(total_,0);
            for(int row:order_){if(row<0||row>=total_||seen[row]){valid=0;break;}seen[row]=1;}}
        MPICheck(MPI_Bcast(&valid,1,MPI_INT,0,MPI_COMM_WORLD),"owned-index validity Bcast");
        if(!valid)throw std::runtime_error("MPI ownership contains missing or duplicate indices");
        if(rank_==0)Stage(label_,"COMM","ownership verified; indexed gather/broadcast ready");
    }
    void Collect(const std::vector<double>&local,double*global,int component,int fields) {
        if(local.size()!=std::size_t(local_)||(rank_==0&&total_&&!global))throw std::runtime_error("invalid MPI gather dimensions");
        if(rank_==0){std::printf("%s | GATHER component %d/%d BEGIN barrier/Gatherv/Bcast\n",label_,component,fields);std::fflush(stdout);}
        const double start=MPI_Wtime();double dummy=0;
        SyncBarrier("field gather barrier");
        MPICheck(MPI_Gatherv(local.empty()?&dummy:local.data(),local_,MPI_DOUBLE,
            rank_==0&&!buffer_.empty()?buffer_.data():&dummy,counts_.data(),offsets_.data(),MPI_DOUBLE,0,MPI_COMM_WORLD),"owned-field Gatherv");
        if(rank_==0)for(int k=0;k<total_;++k)global[order_[k]]=buffer_[k];
        MPICheck(MPI_Bcast(total_?(rank_==0?global:buffer_.data()):&dummy,total_,MPI_DOUBLE,0,MPI_COMM_WORLD),"owned-field Bcast");
        SyncBarrier("field gather completion barrier");
        if(rank_==0){std::printf("%s | GATHER component %d/%d COMPLETE elapsed_seconds=%.6f\n",label_,component,fields,MPI_Wtime()-start);std::fflush(stdout);}
    }
};
#endif

class Progress {
    using Clock=std::chrono::steady_clock;
    const char*label_;
    std::uint64_t total_;
    std::atomic<std::uint64_t>completed_{0};
    std::mutex mutex_;
    Clock::time_point started_=Clock::now(),displayed_=started_;
    int rank_=0;
    bool terminal_=false,distributed_=false;
#ifdef TSP_MPI
    int rounds_=0,tick_=0,interval_=1;
    std::uint64_t global_=0;
    std::vector<int>counts_,offsets_,gathered_;
    void Sync() {
        const int local=static_cast<int>(completed_.load(std::memory_order_relaxed));int global=0;
        // Mirrors R-SCHA v2.0mpi/MPIParallel.h, which deliberately avoids
        // MPI_Allreduce and uses barrier + Gatherv + root sum + Bcast instead.
        SyncBarrier("progress barrier");
        MPICheck(MPI_Gatherv(&local,1,MPI_INT,rank_==0?gathered_.data():nullptr,
            counts_.data(),offsets_.data(),MPI_INT,0,MPI_COMM_WORLD),"progress Gatherv");
        if(rank_==0){long long sum=0;for(int v:gathered_)sum+=v;global=static_cast<int>(sum);}
        MPICheck(MPI_Bcast(&global,1,MPI_INT,0,MPI_COMM_WORLD),"progress Bcast");
        global_=static_cast<std::uint64_t>(global);
    }
#endif
    static void Time(double seconds,char*text) {
        const auto t=static_cast<unsigned long long>(seconds);
        std::snprintf(text,32,"%02llu:%02llu:%02llu",t/3600,(t/60)%60,t%60);
    }
    void Print(Clock::time_point now,bool final=false,bool initial=false) {
        if(rank_!=0)return;
        if(!final&&!initial&&std::chrono::duration<double>(now-displayed_).count()<(terminal_?1:10))return;
        std::uint64_t done=completed_.load(std::memory_order_relaxed);
#ifdef TSP_MPI
        if(distributed_)done=global_;
#endif
        if(!final&&!initial&&done==total_)return;
        const double seconds=std::chrono::duration<double>(now-started_).count();
        char elapsed[32],remaining[32]="--:--:--";Time(seconds,elapsed);
        if(done&&(!final||done==total_))Time(std::ceil(seconds*(total_-done)/done),remaining);else if(!total_)Time(0,remaining);
        const double percent=total_?(done<total_?std::min(99.9,100.*done/total_):100.):100.;const int filled=static_cast<int>(percent/5);
        std::printf("%s%s [%.*s%.*s] %6.1f%% %llu/%llu elapsed %s ETA %s%s%s",
            terminal_?"\r":"",label_,filled,"####################",20-filled,"--------------------",percent,
            static_cast<unsigned long long>(done),static_cast<unsigned long long>(total_),elapsed,remaining,
            final&&done<total_?" stopped":"",terminal_?"   ":"");
        if(!terminal_||final)std::putchar('\n');std::fflush(stdout);displayed_=now;
    }
  public:
    Progress(const char*label,int total,bool distributed=false,int rounds=0):label_(label),total_(total),distributed_(distributed) {
#ifdef TSP_MPI
        if(distributed_){int ranks=1;MPI_Comm_rank(MPI_COMM_WORLD,&rank_);MPI_Comm_size(MPI_COMM_WORLD,&ranks);
            rounds_=rounds?rounds:total/ranks+(total%ranks!=0);interval_=std::max(1,(rounds_-1)/25+1);
            counts_.assign(std::size_t(ranks),1);offsets_.resize(std::size_t(ranks));
            for(int i=0;i<ranks;++i)offsets_[std::size_t(i)]=i;
            if(rank_==0)gathered_.resize(std::size_t(ranks));}
#else
        (void)distributed_;(void)rounds;
#endif
        if(rank_==0) {
#ifdef _WIN32
            terminal_=_isatty(_fileno(stdout))!=0;
#else
            terminal_=::isatty(::fileno(stdout))!=0;
#endif
            if(std::getenv("SLURM_JOB_ID"))terminal_=false;
            if(total_)Print(Clock::now(),false,true);
        }
    }
    void Step(int completed=1) {
        if(completed)completed_.fetch_add(completed,std::memory_order_relaxed);
#ifdef TSP_MPI
        if(distributed_){++tick_;if(tick_%interval_==0||tick_==rounds_){Sync();Print(Clock::now());}return;}
#endif
        std::unique_lock<std::mutex>lock(mutex_,std::try_to_lock);if(lock.owns_lock())Print(Clock::now());
    }
    void Finish() {
        std::lock_guard<std::mutex>lock(mutex_);
#ifdef TSP_MPI
        if(distributed_)Sync();
#endif
        Print(Clock::now(),true);
        if(distributed_&&rank_==0)Stage(label_,"SYNC","all ranks completed observation rounds");
    }
};
}
#endif
