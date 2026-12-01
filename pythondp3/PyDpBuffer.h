// Copyright (C) 2023 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

#include <aocommon/py/uniqueptr.h>

#include "base/DPBuffer.h"

namespace dp3::pythondp3 {

/// Wrapper class around DPBuffer, which allows passing a
/// std::unique_ptr<DPBuffer> to Step::process().
using PyDpBuffer = aocommon::py::PyUniquePointer<dp3::base::DPBuffer>;

}  // namespace dp3::pythondp3
