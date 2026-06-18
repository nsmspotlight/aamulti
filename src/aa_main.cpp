#include <mpi.h>

#include <ctime>
#include <chrono>
#include <cstring>
#include <numeric>
#include <iostream>
#include <algorithm>
#include <sys/time.h>
#include <filesystem>

#include "aa_config.hpp"
#include "aa_device_info.hpp"
#include "aa_splt_shm.hpp"
#include "aa_params.hpp"
#include "aa_pipeline.hpp"
#include "aa_pipeline_api.hpp"
#include "aa_pipeline_wrapper_functions.hpp"
#include "aa_log.hpp"

namespace fs = std::filesystem;
using namespace astroaccelerate;

int main(int argc, char *argv[]) {
  int comm, rank;
  MPI_Init(&argc, &argv);
  MPI_Comm_size(MPI_COMM_WORLD, &comm);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  aa_command_line_arguments cli;
  for (int i = 0; i < argc; i++) {
    cli.input.push_back(argv[i]);
  }
  aa_config cli_configuration(cli);

  std::string scan_path;
  aa_ddtr_plan ddtr_plan;
  aa_config_flags user_flags;
  aa_pipeline::pipeline_option pipeline_options;
  aa_pipeline::pipeline pipeline = cli_configuration.setup(ddtr_plan, user_flags, pipeline_options, scan_path);

  fs::path outdir = fs::path("/lustre_data/spotlight/data");
  fs::path watchdir = outdir / "watched";
  fs::path scandir = outdir / scan_path;
  fs::path rundir = scandir / "FRBPipeData";

  LOG(log_level::notice, "-----------------------------------");
  LOG(log_level::notice, "Pipeline components:");
  for (auto const i : pipeline) LOG(log_level::notice, "    " + component_name(i));
  LOG(log_level::notice, "Component options:");
  for (auto const i : pipeline_options) LOG(log_level::notice, "    " + component_option_description(i));
  LOG(log_level::notice, "-----------------------------------");

  int device = user_flags.selected_card_id;
  aa_device_info selected_device(device);

  int CurRecNum;
  int HDRID, BUFID;
  unsigned char *TimePtr;
  unsigned int CurIterNum;
  unsigned char *BufferPtr;
  struct timeval *timestamps;
  BeamHeaderType *BeamHeader;
  BeamBufferType *BeamBuffer;

  HDRID = shmget(HDRKEY, sizeof(BeamHeaderType), SHM_RDONLY);
  if (HDRID < 0) {
    LOG(log_level::error, "Could not bind to SHM header.");
    return false;
  }

  BeamHeader = (BeamHeaderType *)shmat(HDRID, 0, SHM_RDONLY);
  if ((void *)BeamHeader == (void *)-1) {
    LOG(log_level::error, "Could not read SHM header.");
    return false;
  }

  const int bmid = rank;
  const int nbms = BeamHeader->BeamGenHdr.BeamSteeringParams.nSteeringBeamsPerNode;
  
  const int Nf = BeamHeader->corr.corrpar.channels;
  const int Nt = (int)BLKSAMPS * (int)BCNTBLKS;
  const long BLKSIZE = (long)BLKSAMPS * (long)Nf;
  const long BCNTSIZE = (long)BLKSIZE * (long)BCNTBLKS;

  ScanInfoType* SCAN = &(BeamHeader->ScanTab[0]);

  double ra = SCAN->source.ra_app;
  double dec = SCAN->source.dec_app;
  std::string gtaccode = SCAN->proj.code;
  std::string gtactitle = SCAN->proj.title;
  std::string source = SCAN->source.object;
  std::string observer = SCAN->proj.observer;

  double fch1 = SCAN->source.freq[0] / 1e6;
  const int bandsign = SCAN->source.net_sign[0];
  const double foff = -1 * (BeamHeader->corr.corrpar.f_step / 1e6);
  const double tsamp = BeamHeader->corr.daspar.gsb_final_bw * BeamHeader->BeamGenHdr.SampInterval / (BeamHeader->corr.corrpar.clock / 1e6) * 1e-6;

  const double src_raj = BeamHeader->ScanTab[0].source.ra_app;
  const double src_dej = BeamHeader->ScanTab[0].source.dec_app;
  const std::string src_name = BeamHeader->ScanTab[0].source.object;
  
  if (bandsign == -1)
    fch1 = fch1 - (foff * Nf) + 0.5 * foff;

  // Which band of the GMRT is being used?
  int BAND = 0;
  if ((fch1 >= 300.) && (fch1 <= 500.)) {
      BAND = 3;
  } else if ((fch1 >= 550.) && (fch1 <= 950.)) {
      BAND = 4;
  } else if ((fch1 >= 1060.) && (fch1 <= 1460.)) {
      BAND = 5;
  } else {
      LOG(log_level::error, "Invalid band. Assuming Band 3.");
      BAND = 3;
  }

  // HACK: If we are operating in Band 3, redefine the DM plan,
  // limiting it to 500 pc cm^-3. This is probably not the best
  // way to do this, but as a hack it should suffice for now.
  if (BAND == 3) {
    aa_ddtr_plan new_ddtr_plan;
    new_ddtr_plan.add_dm(0, 150, 0.1, 1, 1);
    new_ddtr_plan.add_dm(150, 300, 0.1, 1, 1);
    new_ddtr_plan.add_dm(300, 500, 0.1, 1, 1);
    ddtr_plan = new_ddtr_plan;
  }
  
  LOG(log_level::notice, "-----------------------------------");
  LOG(log_level::notice, "Observation details:");
  LOG(log_level::notice, "    GTAC Code: " + gtaccode);
  LOG(log_level::notice, "    Observer: " + observer);
  LOG(log_level::notice, "    GTAC Title: " + gtactitle);
  LOG(log_level::notice, "    Source: " + source);
  LOG(log_level::notice, "    Source RA: " + std::to_string(ra) + " rad");
  LOG(log_level::notice, "    Source DEC: " + std::to_string(dec) + " rad");
  LOG(log_level::notice, "    Observing in Band " + std::to_string(BAND) + ".");
  LOG(log_level::notice, "    Band sign: " + std::to_string(bandsign));
  LOG(log_level::notice, "    Number of samples: " + std::to_string(Nt));
  LOG(log_level::notice, "    Number of channels: " + std::to_string(Nf));
  LOG(log_level::notice, "    Frequency of first channel: " + std::to_string(fch1) + " MHz");
  LOG(log_level::notice, "    Channel width: " + std::to_string(foff) + " MHz");
  LOG(log_level::notice, "    Sampling time: " + std::to_string(tsamp * 1e3) + " ms");
  LOG(log_level::notice, "-----------------------------------");
  
  aa_filterbank_metadata header(
      7, 7, 1, "UNKNOWN", src_name, 0,
      0, 0, 0, src_raj, src_dej, 0, tsamp, 8,
      Nt, fch1, foff, 0, 0, 0, Nf, 1, 0, 0);

  const long BufferSize = BLKSIZE * (long)MAXBLKS * (long)nbms;
  BUFID = shmget(BUFKEY, sizeof(BeamBufferType) + BufferSize, SHM_RDONLY);
  if (BUFID < 0) {
    LOG(log_level::error, "Could not bind to SHM buffer.");
    return false;
  }

  BeamBuffer = (BeamBufferType *)shmat(BUFID, 0, SHM_RDONLY);
  if ((void *)BeamBuffer == (void *)-1) {
    LOG(log_level::error, "Could not read SHM buffer.");
    return false;
  }

  if (BeamBuffer->isempty) {
    CurRecNum = BeamBuffer->currec;
    CurIterNum = BeamBuffer->curblk;
  } else {
    CurRecNum = (BeamBuffer->currec - 1) % MAXBLKS;
    CurIterNum = BeamBuffer->curblk - 1;
  }

  timestamps = &BeamBuffer->timestamps[0];
  BufferPtr = ((unsigned char *)BeamBuffer) + sizeof(BeamBufferType);
  
  std::ofstream ofs;
  ofs.open(watchdir / "curdir.txt");
  ofs << scan_path;
  ofs.close();

  MPI_Barrier(MPI_COMM_WORLD);
  
  if (fs::create_directory(rundir)) {
    LOG(log_level::notice, "Run directory created.");
  } else {
    LOG(log_level::error, "Could not create run directory.")
  }

  std::ofstream bfs;
  int iBLK, BLKREC;
  int bcnt = 0, SKIP = 0;
  unsigned int BLK = 0, BLKBEG = 0, BLKEND = 0;
  bfs.open(watchdir / "bcnt.txt");

  std::ofstream timings;
  timings.open(rundir / "timings.txt");

  fs::current_path(rundir);
  while (true) {
    if (bcnt != 0) SKIP = 1;

    while (BeamBuffer->isempty) {
      LOG(log_level::dev_debug, "WAITING: No data in buffer.");
      sleep(2);
    }

    CurRecNum = (BeamBuffer->currec - 1) % MAXBLKS;
    CurIterNum = BeamBuffer->curblk - 1;

    bool SET = (bcnt == 0);
    if (SET) {
      BLKBEG = CurIterNum;
      BLKEND = BLKBEG + BCNTBLKS - 1;
    }

    bool RESET = (CurIterNum - BLKBEG >= (MAXBLKS - 1));
    if (RESET) {
      LOG(log_level::warning, "Data lost. Reset.");
      BLKBEG = CurIterNum;
      BLKEND = BLKBEG + BCNTBLKS - 1;
    }

    std::vector<unsigned char> temp_buffer;
    std::vector<unsigned short> input_buffer;
    temp_buffer.resize((size_t)Nf);
    input_buffer.resize((size_t)nbms * (size_t)BCNTSIZE);

    std::vector<double> buftimes;
    for (BLK = BLKBEG; BLK <= BLKEND; BLK++) {
      while (BeamBuffer->active == 0) {
        LOG(log_level::dev_debug, "WAITING: Shared memory is not active.");
        sleep(2);
      }

      while (BLK >= BeamBuffer->curblk) {
        LOG(log_level::dev_debug, "WAITING: Data being written.");
        sleep(2);
      }

      iBLK = (int)(BLK - BLKBEG);
      BLKREC = (int)(BLK % MAXBLKS);

      LOG(log_level::dev_debug, "Buffer block being read: " + std::to_string(iBLK));
      LOG(log_level::dev_debug, "Iteration number being read: " + std::to_string(BLK));
      LOG(log_level::dev_debug, "Shared memory block being read: " + std::to_string(BLKREC));

      if (SET && (BLK == BLKBEG) && (rank == 0)) {
        char buf[256], tmbuf[128];
        struct timeval timestamp = timestamps[BLKREC];
        struct std::tm isttime = *std::localtime(&timestamp.tv_sec);
        strftime(tmbuf, sizeof(tmbuf), "%Y-%m-%dT%H:%M:%S", &isttime);
        snprintf(buf, sizeof(buf), "%d %s.%06ld", BLK, tmbuf, timestamp.tv_usec);

        std::ofstream ofs;
        ofs.open(watchdir / "reftime.txt");
        ofs << buf << std::endl;
        ofs.close();

        LOG(log_level::notice, "Reference time updated.");
      }

      TimePtr = BufferPtr + (BLKSIZE * nbms * BLKREC);

      std::vector<double> copytimes;
      auto buftic = std::chrono::high_resolution_clock::now();
      for (int i = 0; i < nbms; i++) {
        for (int j = 0; j < BLKSAMPS; j++) {
          memcpy(&temp_buffer[0], TimePtr + (i * BLKSIZE) + (j * Nf), Nf);
          auto copytic = std::chrono::high_resolution_clock::now();
          for (int c = 0; c < Nf; c++) {
            (input_buffer)[c + (i * BCNTSIZE) + (j + iBLK * BLKSAMPS) * Nf] = (unsigned short)temp_buffer[c];
          }
          auto copytoc = std::chrono::high_resolution_clock::now();
          std::chrono::duration<double, std::micro> copytime = copytoc - copytic;
          copytimes.push_back(copytime.count());
        }
      }
      auto buftoc = std::chrono::high_resolution_clock::now();
      std::chrono::duration<double> buftime = buftoc - buftic;
      buftimes.push_back(buftime.count());
      if (rank == 0) {
        auto totalcopytime = std::reduce(copytimes.begin(), copytimes.end());
        auto const ncopytimes = static_cast<double>(copytimes.size());
        auto meancopytime = totalcopytime / ncopytimes;
        timings << "COPIES TO AA (TOTAL) = ";
        timings << std::to_string(totalcopytime);
        timings << " us" << std::endl;
        timings << "COPIES TO AA (MEAN) = ";
        timings << std::to_string(meancopytime);
        timings << " us" << std::endl;
      }
      
      CurRecNum = (CurRecNum + 1) % MAXBLKS;
      CurIterNum++;
    }

    std::vector<double> pipetimes;
    std::vector<double> pipecfgtimes;
    std::vector<double> piperuntimes;
    for (int i = 0; i < nbms; i++) {
      auto pipecfgtic = std::chrono::high_resolution_clock::now();
      int bm = bmid * nbms + i;
      std::string beamdir = "BM" + std::to_string(bm);
      
      if (SET) {
        if (fs::create_directory(beamdir)) {
          LOG(log_level::notice, "Beam directory " + beamdir + " created.");
        } else {
          LOG(log_level::error, "Could not create beam directory.")
        }
      }
      
      fs::current_path(beamdir);

      if (fs::create_directory(std::to_string(bcnt))) {
        LOG(log_level::debug, "Buffer directory created.");
      } else {
        LOG(log_level::error, "Could not create buffer directory.");
      }
      fs::current_path(std::to_string(bcnt));

      aa_pipeline_api<unsigned short> pipeline_manager(
          pipeline, pipeline_options, header, 
          input_buffer.data() + (size_t)i * (size_t)BCNTSIZE,
          selected_device);
  
      bool msd_baseline_noise = false;
      if (pipeline_options.find(
              aa_pipeline::component_option::msd_baseline_noise) !=
          pipeline_options.end()) {
        msd_baseline_noise = true;
      }
  
      ddtr_plan.set_enable_msd_baseline_noise(msd_baseline_noise);
  
      if (pipeline_manager.bind(ddtr_plan)) {
        LOG(log_level::debug, "Dedispersion plan bound successfully.");
      } else {
        LOG(log_level::error, "Could not bind dedispersion plan.");
      }
  
      aa_analysis_plan::selectable_candidate_algorithm candidate_algorithm =
          aa_analysis_plan::selectable_candidate_algorithm::peak_filtering;
  
      if (pipeline.find(aa_pipeline::component::analysis) != pipeline.end()) {
        aa_analysis_plan analysis_plan(
            pipeline_manager.ddtr_strategy(), user_flags.sigma_cutoff,
            user_flags.sigma_constant, user_flags.max_boxcar_width_in_sec,
            candidate_algorithm, msd_baseline_noise);
        if (pipeline_manager.bind(analysis_plan)) {
          LOG(log_level::debug, "Analysis plan bound successfully.");
        } else {
          LOG(log_level::error, "Could not bind analysis plan.");
        }
      }
  
      for (size_t i = 0; i < ddtr_plan.range(); i++) {
        LOG(log_level::dev_debug,
            std::to_string(ddtr_plan.user_dm(i).low) + " " +
                std::to_string(ddtr_plan.user_dm(i).high) + " " +
                std::to_string(ddtr_plan.user_dm(i).step) + " " +
                std::to_string(ddtr_plan.user_dm(i).inBin) + " " +
                std::to_string(ddtr_plan.user_dm(i).outBin));
      }
  
      if (pipeline_manager.ready()) {
        LOG(log_level::notice, "Pipeline is ready.");
      } else {
        LOG(log_level::error, "Pipeline is not ready.");
      }
      auto pipecfgtoc = std::chrono::high_resolution_clock::now();
      std::chrono::duration<double> pipecfgtime = pipecfgtoc - pipecfgtic;
      pipecfgtimes.push_back(pipecfgtime.count());
 
      auto piperuntic = std::chrono::high_resolution_clock::now();
      if (pipeline_manager.run()) {
        LOG(log_level::notice, "Buffer analysed successfully.");
      } else {
        LOG(log_level::error, "The pipeline could not start or had errors.");
      }
      auto piperuntoc = std::chrono::high_resolution_clock::now();
      std::chrono::duration<double> piperuntime = piperuntoc - piperuntic;
      piperuntimes.push_back(piperuntime.count());
      pipetimes.push_back(pipecfgtime.count() + piperuntime.count());
       
      LOG(log_level::notice, "Finished with buffer count " + std::to_string(bcnt) + ".");
      fs::current_path(rundir);
    }
    MPI_Barrier(MPI_COMM_WORLD);

    if (rank == 0) {
      auto totalbuftime = std::reduce(buftimes.begin(), buftimes.end());
      auto const nbuftimes = static_cast<double>(buftimes.size());
      auto meanbuftime = totalbuftime / nbuftimes;
      timings << "BLOCK READS" << std::endl;
      timings << "===========" << std::endl;
      for (auto buftime: buftimes) {
          timings << std::to_string(buftime);
          timings << " s" << std::endl;
      }
      timings << "BLOCK READS (TOTAL) = ";
      timings << std::to_string(totalbuftime);
      timings << " s" << std::endl;
      timings << "BLOCK READS (MEAN) = ";
      timings << std::to_string(meanbuftime);
      timings << " s" << std::endl;

      auto totalpipecfgtime = std::reduce(pipecfgtimes.begin(), pipecfgtimes.end());
      auto const npipecfgtimes = static_cast<double>(pipecfgtimes.size());
      auto meanpipecfgtime = totalpipecfgtime / npipecfgtimes;
      timings << "PIPELINE CFGS" << std::endl;
      timings << "=============" << std::endl;
      for (auto pipecfgtime: pipecfgtimes) {
          timings << std::to_string(pipecfgtime);
          timings << " s" << std::endl;
      }
      timings << "PIPELINE CFGS (TOTAL) = ";
      timings << std::to_string(totalpipecfgtime);
      timings << " s" << std::endl;
      timings << "PIPELINE CFGS (MEAN) = ";
      timings << std::to_string(meanpipecfgtime);
      timings << " s" << std::endl;

      auto totalpiperuntime = std::reduce(piperuntimes.begin(), piperuntimes.end());
      auto const npiperuntimes = static_cast<double>(piperuntimes.size());
      auto meanpiperuntime = totalpiperuntime / npiperuntimes;
      timings << "PIPELINE RUNS" << std::endl;
      timings << "=============" << std::endl;
      for (auto piperuntime: piperuntimes) {
          timings << std::to_string(piperuntime);
          timings << " s" << std::endl;
      }
      timings << "PIPELINE RUNS (TOTAL) = ";
      timings << std::to_string(totalpiperuntime);
      timings << " s" << std::endl;
      timings << "PIPELINE RUNS (MEAN) = ";
      timings << std::to_string(meanpiperuntime);
      timings << " s" << std::endl;

      auto totalpipetime = std::reduce(pipetimes.begin(), pipetimes.end());
      auto const npipetimes = static_cast<double>(pipetimes.size());
      auto meanpipetime = totalpipetime / npipetimes;
      timings << "PIPELINE CFGS + RUNS" << std::endl;
      timings << "=============" << std::endl;
      for (auto pipetime: pipetimes) {
          timings << std::to_string(pipetime);
          timings << " s" << std::endl;
      }
      timings << "PIPELINE CFGS + RUNS (TOTAL) = ";
      timings << std::to_string(totalpipetime);
      timings << " s" << std::endl;
      timings << "PIPELINE CFGS + RUNS (MEAN) = ";
      timings << std::to_string(meanpipetime);
      timings << " s" << std::endl;
    }

    if (rank == 0) {
      char buf[256], tmbuf[128];
      struct timeval timestamp = timestamps[(int)(BLKBEG % MAXBLKS)];
      struct std::tm isttime = *std::localtime(&timestamp.tv_sec);
      strftime(tmbuf, sizeof(tmbuf), "%Y-%m-%dT%H:%M:%S", &isttime);
      snprintf(buf, sizeof(buf), "%s.%06ld", tmbuf, timestamp.tv_usec);
      bfs << std::to_string(bcnt) << " ";
      bfs << std::to_string(BLKBEG) << " ";
      bfs << std::to_string(BLKEND) << " ";
      bfs << std::to_string((int)(BLKBEG % MAXBLKS)) << " ";
      bfs << buf << std::endl;
    }
    
    bcnt++;
    BLKBEG = BLKBEG + BCNTBLKS - SKIP;
    BLKEND = BLKEND + BCNTBLKS - SKIP;
  }
  MPI_Finalize();
  return 0;
}
