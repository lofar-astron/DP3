#ifndef DP3_COMMON_SOLUTION_TABLE_CACHE_H_
#define DP3_COMMON_SOLUTION_TABLE_CACHE_H_

#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <tuple>

#include <schaapcommon/h5parm/soltab.h>

namespace dp3::common {

/// Holds solution tables that are read completely into memory, using
/// schaapcommon::h5parm::H5Cache. OneApplyCal steps that apply solutions from
/// the same table, such as the per-direction applycal sub-steps of
/// H5ParmPredict, can share these tables, so that each table is read from disk
/// only once.
class SolutionTableCache {
 public:
  /// Returns the table read into memory, reading it from disk the first time
  /// it is requested. Returns nullptr when H5Cache does not support the axes of
  /// the table; the caller should then read from the table on disk.
  /// @param h5parm_name File name of the h5parm.
  /// @param solset_name Name of the solset, or empty to use the only solset.
  /// @param soltab_name Name of the solution table, e.g. "amplitude000".
  std::shared_ptr<schaapcommon::h5parm::SolTab> Get(
      const std::string& h5parm_name, const std::string& solset_name,
      const std::string& soltab_name, std::mutex& h5mutex);

 private:
  using Key = std::tuple<std::string, std::string, std::string>;
  std::map<Key, std::shared_ptr<schaapcommon::h5parm::SolTab>> tables_;
};

}  // namespace dp3::common

#endif
