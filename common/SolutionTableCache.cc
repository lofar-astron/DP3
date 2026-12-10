#include "SolutionTableCache.h"

#include <aocommon/logger.h>

#include <schaapcommon/h5parm/h5cache.h>
#include <schaapcommon/h5parm/h5parm.h>

using schaapcommon::h5parm::H5Cache;
using schaapcommon::h5parm::H5Parm;
using schaapcommon::h5parm::SolTab;

namespace dp3::common {

/// Returns true when H5Cache can hold @p table. H5Cache requires the axes time,
/// freq, ant and dir, and optionally pol, and takes the size of each axis from
/// the axis values instead of from the dataset. It also orders its values with
/// frequency varying fastest, which is only interpreted correctly when the time
/// axis comes before the frequency axis.
bool IsCacheable(const SolTab& table) {
  const size_t n_axes = table.NumAxes();
  if (n_axes != 4 && n_axes != 5) return false;
  for (const char* name : {"time", "freq", "ant", "dir"}) {
    if (!table.HasAxis(name)) return false;
  }
  if (n_axes == 5 && !table.HasAxis("pol")) return false;
  if (table.GetAxisIndex("freq") < table.GetAxisIndex("time")) return false;

  if (table.GetRealAxis("time").size() != table.GetAxis("time").size ||
      table.GetRealAxis("freq").size() != table.GetAxis("freq").size ||
      table.GetStringAxis("ant").size() != table.GetAxis("ant").size ||
      table.GetStringAxis("dir").size() != table.GetAxis("dir").size) {
    return false;
  }
  if (table.HasAxis("pol")) {
    // H5Cache assumes 2 polarizations if the pol axis has no values.
    const size_t n_polarizations =
        table.Exists("pol") ? table.GetStringAxis("pol").size() : 2;
    if (n_polarizations != table.GetAxis("pol").size) return false;
  }
  return true;
}

std::shared_ptr<SolTab> SolutionTableCache::Get(const std::string& h5parm_name,
                                                const std::string& solset_name,
                                                const std::string& soltab_name,
                                                std::mutex& h5mutex) {
  const std::lock_guard<std::mutex> lock(h5mutex);
  const Key key(h5parm_name, solset_name, soltab_name);
  const auto found = tables_.find(key);
  if (found != tables_.end()) return found->second;

  constexpr bool kForceNewFile = false;
  constexpr bool kForceNewSolSet = false;
  H5Parm h5parm(h5parm_name, kForceNewFile, kForceNewSolSet, solset_name);
  const SolTab& table = h5parm.GetSolTab(soltab_name);
  std::shared_ptr<SolTab> cached_table;
  if (IsCacheable(table)) {
    aocommon::Logger::Debug << "Reading solution table " << soltab_name
                            << " of " << h5parm_name << " into memory.\n";
    // H5Cache needs the HDF5 group of the table, which H5Parm does not expose.
    H5::H5File file(h5parm_name, H5F_ACC_RDONLY);
    H5::Group group =
        file.openGroup("/" + h5parm.GetSolSetName() + "/" + soltab_name);
    cached_table = std::make_shared<H5Cache>(group);
  } else {
    aocommon::Logger::Debug << "The axes of solution table " << soltab_name
                            << " of " << h5parm_name
                            << " do not allow reading it into memory; it is "
                               "read from disk when needed.\n";
  }
  tables_.emplace(key, cached_table);
  return cached_table;
}

}  // namespace dp3::common
