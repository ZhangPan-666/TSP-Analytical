#pragma once
#include "_TSP_core.h"
#include "_TSP_runtime.h"

#ifndef TSP_WORKFLOW_INCLUDED
#define TSP_WORKFLOW_INCLUDED
#include <atomic>
#include <cstdio>
#include <exception>
#include <mutex>
namespace TSP { namespace work_detail {
inline void ReportParameters(const Input&in,int kind,int mode,int ranks) {
    const bool magnetic=kind==1||kind==3;
    tsp_detail::ParameterReport report(magnetic?"TSP-M":"TSP-G",kind,mode,ranks);
    report.Line("Method","Analytical TSP | no spatial quadrature");
    report.Line("Input / output","%s -> %s",magnetic?"TFM.ForPar":"TFG.ForPar",magnetic?"Result_TFM.dat":"Result_TFG.dat");
    report.Line("Source prisms","%d",in.models);
    report.Line("Observations","%d",in.points);
    report.Line("Length convention","consistent input units | no automatic rescaling");
    report.Range("Inner radius R1",in.model[6].data(),in.models);
    report.Range("Outer radius R2",in.model[7].data(),in.models);
    if(magnetic) {
        report.Line("Magnetization","source-centre NEU components");
        for(int k=0;k<3;++k)report.Range(k==0?"M north":k==1?"M east":"M up",in.model[8+k].data(),in.models);
    }else report.Range("Density",in.model[8].data(),in.models);
    report.Range("Longitude (deg)",in.coordinates[0].data(),in.points);
    report.Range("Latitude (deg)",in.coordinates[1].data(),in.points);
    report.Range("Observer radius",in.coordinates[2].data(),in.points);
    const Options options;
    report.Line("Requested abs/rel","%.3e / %.3e",options.absolute_tolerance,options.relative_tolerance);
    report.Line("Normalization","%s",magnetic?"no permeability factor applied":"G = 1; density included");
    report.End();
}

template<bool MagneticField,bool Parallel> int run() {
    try {
        Input in(MagneticField?"TFM.ForPar":"TFG.ForPar",MagneticField);
        constexpr int fields=MagneticField?10:20;
        std::array<const double*,MagneticField?11:9>model;
        for(std::size_t k=0;k<model.size();++k)model[k]=in.model[k].data();
        std::array<std::vector<double>,fields>values;for(auto&v:values)v.resize(in.points);
        std::exception_ptr failure;std::mutex lock;std::atomic<bool>failed{false};
        ReportParameters(in,MagneticField?1:0,Parallel?1:0,1);
        tsp_detail::Progress progress(MagneticField?"TSP-M":"TSP-G",in.points);
#ifdef _OPENMP
        #pragma omp parallel for if(Parallel) schedule(dynamic)
#endif
        for(int i=0;i<in.points;++i) {
            if(failed.load())continue;
            try {
                const auto a=coordinate(in.models,model,in.coordinates[1][i],in.coordinates[0][i],in.coordinates[2][i]);
                for(int k=0;k<fields;++k)values[k][i]=a[k];
                progress.Step();
            } catch(...) {std::lock_guard<std::mutex>guard(lock);if(!failure)failure=std::current_exception();failed.store(true);}
        }
        progress.Finish();
        if(failure)std::rethrow_exception(failure);
        std::array<const double*,fields>out;
        if constexpr(MagneticField)for(int k=0;k<10;++k)out[k]=values[k].data();
        else for(int k=0;k<20;++k)out[k]=values[GravityOrder[k]].data();
        tsp_detail::Stage(MagneticField?"TSP-M":"TSP-G","WRITE","writing result file...");
        write_result(MagneticField?"Result_TFM.dat":"Result_TFG.dat",in,out);
        std::printf("%s | DONE observations=%d output=%s\n",MagneticField?"TSP-M":"TSP-G",in.points,MagneticField?"Result_TFM.dat":"Result_TFG.dat");
        return 0;
    } catch(const std::exception&e) {std::fprintf(stderr,"%s\n",e.what());return 1;}
}
}}

#ifdef TSP_MPI
#include <mpi.h>
#include <cstdio>
namespace TSP {namespace work_detail {
template<int Kind> int run_mpi(int argc,char**argv) {
    MPI_Init(&argc,&argv);int rank=0,ranks=1;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&ranks);
    tsp_detail::MPICheck(MPI_Comm_set_errhandler(MPI_COMM_WORLD,MPI_ERRORS_RETURN),"MPI error handler");
    try {
        constexpr bool magnetic=Kind==1||Kind==3;constexpr int outputs=magnetic?10:20;
        constexpr int fields=Kind==2?1:Kind==3?3:outputs;
        Input input(magnetic?"TFM.ForPar":"TFG.ForPar",magnetic);const auto&c=input.coordinates;
        std::array<const double*,magnetic?11:9>model;
        for(std::size_t k=0;k<model.size();++k)model[k]=input.model[k].data();
        const auto owned=tsp_detail::OwnedRange(input.points,rank,ranks);const int begin=owned.first,end=owned.second;
        const int rounds=input.points/ranks+(input.points%ranks!=0);
        std::array<std::vector<double>,fields>values;
        for(auto&v:values)v.resize(end-begin);
        constexpr std::uint32_t mask=Kind==2?15:Kind==3?1023:tsp_math::JET_FULL_MASK;tsp_math::JetScope scope(mask);
        if(rank==0)ReportParameters(input,Kind,2,ranks);
        tsp_detail::IndexedGather gather(input.points,begin,end,magnetic?"TSP-M":"TSP-G");
        tsp_detail::Progress progress(magnetic?"TSP-M":"TSP-G",input.points,true);
        for(int position=0;position<rounds;++position) {const int i=begin+position;
            if(i<end){
            const auto a=coordinate(input.models,model,c[1][i],c[0][i],c[2][i]);
            for(int k=0;k<fields;++k)values[k][i-begin]=a[Kind==2?3:Kind==3?k+1:k];
            }
            progress.Step(i<end);
        }
        progress.Finish();
        if(rank==0)tsp_detail::Stage(magnetic?"TSP-M":"TSP-G","GATHER","collecting output components...");
        std::array<std::vector<double>,fields>gathered;
        for(int k=0;k<fields;++k){if(rank==0)gathered[k].resize(input.points);
            gather.Collect(values[k],rank==0?gathered[k].data():nullptr,k+1,fields);}
        if(rank==0) {
            std::array<const double*,outputs>output{};
            if constexpr(Kind==3)for(int k=0;k<3;++k)output[k+1]=gathered[k].data();
            else if constexpr(Kind==2)output[3]=gathered[0].data();
            else if constexpr(magnetic)for(int k=0;k<10;++k)output[k]=gathered[k].data();
            else for(int k=0;k<20;++k)output[k]=gathered[GravityOrder[k]].data();
            tsp_detail::Stage(magnetic?"TSP-M":"TSP-G","WRITE","writing result file...");
            write_result(magnetic?"Result_TFM.dat":"Result_TFG.dat",input,output);
            std::printf("%s | DONE kind=%d ranks=%d observations=%d output=%s\n",magnetic?"TSP-M":"TSP-G",Kind,ranks,input.points,magnetic?"Result_TFM.dat":"Result_TFG.dat");
        }
    }catch(const std::exception&e){std::fprintf(stderr,"Rank %d: %s\n",rank,e.what());MPI_Abort(MPI_COMM_WORLD,1);return 1;}
    if(rank==0)tsp_detail::Stage(Kind==1||Kind==3?"TSP-M":"TSP-G","FINALIZE","closing MPI...");
    MPI_Finalize();
    if(rank==0)tsp_detail::Stage(Kind==1||Kind==3?"TSP-M":"TSP-G","FINISHED","MPI closed; program exiting");return 0;
}
}}
#endif
#endif
