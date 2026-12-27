//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/export.h>
#ifndef RDKIT_GILSAFE_H
#define RDKIT_GILSAFE_H

// This is used by both the Boost.Python and nanobind wrappers. Include it after
// the header for whichever of those is being used.
#include <Python.h>

#include <memory>
#include <utility>

namespace RDKit {

//! Moves a Python object wrapper (python::object, nb::object, etc.) into a
//! shared_ptr which can be copied and destroyed without holding the GIL
/*!
  Functors which wrap Python callables end up in std::functions that the C++
  code is free to copy and destroy while the GIL is released. If the functor
  holds the Python object by value, each of those operations changes the
  object's reference count, which isn't safe without the GIL. Copying the
  shared_ptr doesn't touch the Python reference count, and the deleter acquires
  the GIL before releasing the object.

  The GIL must be held when calling this and when using the object.
*/
template <typename T>
std::shared_ptr<T> makeGILSafe(T obj) {
  return std::shared_ptr<T>(new T(std::move(obj)), [](T *ptr) {
#if PY_VERSION_HEX >= 0x030D0000
    const bool haveGIL = PyThreadState_GetUnchecked() != nullptr;
#else
    const bool haveGIL = _PyThreadState_UncheckedGet() != nullptr;
#endif
    // Py_IsInitialized() is already false while the interpreter is shutting
    // down, but it's fine to release objects then if we hold the GIL.
    if (haveGIL) {
      delete ptr;
    } else if (Py_IsInitialized()) {
      const auto state = PyGILState_Ensure();
      delete ptr;
      PyGILState_Release(state);
    }
    // otherwise the interpreter is gone and all we can do is leak the object
  });
}

}  // namespace RDKit

#endif
