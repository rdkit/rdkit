//
// Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors
//
//  @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
/*! \file Dict.h

  \brief Defines the Dict class

*/
#include <RDGeneral/export.h>
#ifndef RD_DICT_H_012020
#define RD_DICT_H_012020

#include <algorithm>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>
#include "RDValue.h"
#include "Exceptions.h"
#include <RDGeneral/BoostStartInclude.h>
#include <boost/lexical_cast.hpp>
#include <RDGeneral/BoostEndInclude.h>

namespace RDKit {
using STR_VECT = std::vector<std::string>;

class RDKIT_RDGENERAL_EXPORT Dict;
namespace detail {
void restoreComputedProps(Dict &dict);
// Keep the flag with the value so it follows dictionary copies and erases.
inline constexpr short computedFlag = 1;
inline bool isComputed(const RDValue &value) {
  return value.reserved_tag & computedFlag;
}
}  // namespace detail

//! \brief The \c Dict class can be used to store objects of arbitrary
//!        type keyed by \c strings.
//!
//!  The actual storage is done using \c RDValue objects.
//!
class RDKIT_RDGENERAL_EXPORT Dict {
 public:
  struct Pair {
    std::string key;
    RDValue val;

    Pair() : key(), val() {}
    explicit Pair(std::string s) : key(std::move(s)), val() {}
    explicit Pair(std::string_view s) : key(std::string(s)), val() {}
    Pair(std::string s, const RDValue &v) : key(std::move(s)), val(v) {}
    Pair(std::string_view s, const RDValue &v) : key(std::string(s)), val(v) {}
    // In the case you are holding onto an rdvalue outside of a dictionary
    //  or other container, you kust call cleanup to release non POD memory.
    void cleanup() { RDValue::cleanup_rdvalue(val); }
  };

  using DataType = std::vector<Pair>;

  Dict() {}

  Dict(const Dict &other) : _data(other._data) {
    _hasNonPodData = other._hasNonPodData;
    if (other._hasNonPodData) {  // other has non pod data, need to copy
      std::vector<Pair> data(other._data.size());
      _data.swap(data);
      for (size_t i = 0; i < _data.size(); ++i) {
        _data[i].key = other._data[i].key;
        copy_rdvalue(_data[i].val, other._data[i].val);
      }
    }
  }

  Dict(Dict &&other) noexcept = default;

  ~Dict() {
    reset();  // to clear pointers if necessary
  }

  void update(const Dict &other, bool preserveExisting = false) {
    if (!preserveExisting) {
      *this = other;
    } else {
      if (other._hasNonPodData) {
        _hasNonPodData = true;
      }
      for (const auto &opair : other._data) {
        Pair *target = nullptr;
        for (auto &dpair : _data) {
          if (dpair.key == opair.key) {
            target = &dpair;
            break;
          }
        }

        if (!target) {
          // need to create blank entry and copy
          _data.push_back(Pair(opair.key));
          copy_rdvalue(_data.back().val, opair.val);
        } else {
          // As with setProp(), overwriting a computed key keeps it computed.
          const bool wasComputed = detail::isComputed(target->val);
          copy_rdvalue(target->val, opair.val);
          if (wasComputed) {
            target->val.reserved_tag |= detail::computedFlag;
          }
        }
      }
    }
  }

  Dict &operator=(const Dict &other) {
    if (this == &other) {
      return *this;
    }
    if (_hasNonPodData) {
      reset();
    }

    if (other._hasNonPodData) {
      std::vector<Pair> data(other._data.size());
      _data.swap(data);
      for (size_t i = 0; i < _data.size(); ++i) {
        _data[i].key = other._data[i].key;
        copy_rdvalue(_data[i].val, other._data[i].val);
      }
    } else {
      _data = other._data;
    }
    _hasNonPodData = other._hasNonPodData;
    return *this;
  }

  Dict &operator=(Dict &&other) noexcept {
    if (this == &other) {
      return *this;
    }
    if (_hasNonPodData) {
      reset();
    }
    _hasNonPodData = other._hasNonPodData;
    other._hasNonPodData = false;
    _data = std::move(other._data);
    return *this;
  }

  //----------------------------------------------------------
  //! \brief Returns the number of entries in the dictionary
  std::size_t size() const { return _data.size(); }

  //! \brief Returns whether the dictionary is empty
  bool empty() const { return _data.empty(); }

  using const_iterator = DataType::const_iterator;
  const_iterator begin() const { return _data.begin(); }
  const_iterator end() const { return _data.end(); }

  //! \brief Appends a populated Pair to the dictionary.
  void insert(Pair &&pair) {
    _hasNonPodData |= pair.val.needsCleanup();
    _data.push_back(std::move(pair));
  }

  //! \brief Bulk-appends a vector of Pairs, moving them into the dictionary.
  void extend(std::vector<Pair> &&pairs) {
    for (auto &p : pairs) {
      _hasNonPodData |= p.val.needsCleanup();
    }
    _data.insert(_data.end(), std::make_move_iterator(pairs.begin()),
                 std::make_move_iterator(pairs.end()));
  }

  //! \brief Returns a const reference to the RDValue for a key.
  //! Throws KeyErrorException if the key is not found.
  const RDValue &getRDValue(const std::string_view what) const {
    for (const auto &data : _data) {
      if (data.key == what) {
        return data.val;
      }
    }
    throw KeyErrorException(what);
  }

  //----------------------------------------------------------

  //! \brief Returns whether or not the dictionary contains a particular
  //!        key.
  bool hasVal(const std::string_view what) const {
    for (const auto &data : _data) {
      if (data.key == what) {
        return true;
      }
    }
    return false;
  }

  //----------------------------------------------------------
  //! Returns the set of keys in the dictionary
  /*!
     \return  a \c STR_VECT
  */
  STR_VECT keys() const {
    STR_VECT res;
    res.reserve(_data.size());
    for (const auto &item : _data) {
      res.push_back(item.key);
    }
    return res;
  }

  //----------------------------------------------------------
  //! \brief Gets the value associated with a particular key
  /*!
     \param what  the key to lookup
     \param res   a reference used to return the result

     <b>Notes:</b>
      - If \c res is a \c std::string, every effort will be made
        to convert the specified element to a string using the
        \c boost::lexical_cast machinery.
      - If the dictionary does not contain the key \c what,
        a KeyErrorException will be thrown.
  */
  template <typename T>
  void getVal(const std::string_view what, T &res) const {
    res = getVal<T>(what);
  }

  //! \overload
  template <typename T>
  T getVal(const std::string_view what) const {
    for (auto &data : _data) {
      if (data.key == what) {
        return from_rdvalue<T>(data.val);
      }
    }
    throw KeyErrorException(what);
  }

  //! \overload
  void getVal(const std::string_view what, std::string &res) const {
    for (const auto &i : _data) {
      if (i.key == what) {
        rdvalue_tostring(i.val, res);
        return;
      }
    }
    throw KeyErrorException(what);
  }

  //----------------------------------------------------------
  //! \brief Potentially gets the value associated with a particular key
  //!        returns true on success/false on failure.
  /*!
     \param what  the key to lookup
     \param res   a reference used to return the result

     <b>Notes:</b>
      - If \c res is a \c std::string, every effort will be made
        to convert the specified element to a string using the
        \c boost::lexical_cast machinery.
      - If the dictionary does not contain the key \c what,
        a KeyErrorException will be thrown.
  */
  template <typename T>
  bool getValIfPresent(const std::string_view what, T &res) const {
    for (const auto &data : _data) {
      if (data.key == what) {
        res = from_rdvalue<T>(data.val);
        return true;
      }
    }
    return false;
  }

  //! \overload
  bool getValIfPresent(const std::string_view what, std::string &res) const {
    for (const auto &i : _data) {
      if (i.key == what) {
        rdvalue_tostring(i.val, res);
        return true;
      }
    }
    return false;
  }

  //----------------------------------------------------------
  //! \brief Sets the value associated with a key
  /*!

     \param what the key to set
     \param val  the value to store

     <b>Notes:</b>
        - If \c val is a <tt>const char *</tt>, it will be converted
           to a \c std::string for storage.
        - If the dictionary already contains the key \c what,
          the value will be replaced.
  */
  template <typename T>
  void setVal(const std::string_view what, T &val) {
    setValImpl(what, val, false);
  }

  template <typename T>
  void setPODVal(const std::string_view what, T val) {
    setValImpl(what, val, false);
  }

  void setVal(const std::string_view what, bool val) {
    setValImpl(what, val, false);
  }

  void setVal(const std::string_view what, double val) {
    setValImpl(what, val, false);
  }

  void setVal(const std::string_view what, float val) {
    setValImpl(what, val, false);
  }

  void setVal(const std::string_view what, int val) {
    setValImpl(what, val, false);
  }

  void setVal(const std::string_view what, unsigned int val) {
    setValImpl(what, val, false);
  }

  void setVal(const std::string_view what, const char *val) {
    setValImpl(what, val, false);
  }

  //----------------------------------------------------------
  //! \brief Clears the value associated with a particular key,
  //!     removing the key from the dictionary.
  /*!

     \param what the key to clear

  */
  void clearVal(const std::string_view what) {
    for (auto it = _data.begin(); it < _data.end(); ++it) {
      if (it->key == what) {
        if (_hasNonPodData) {
          RDValue::cleanup_rdvalue(it->val);
        }
        _data.erase(it);
        return;
      }
    }
  }

  //----------------------------------------------------------
  //! \brief Clears all keys (and values) from the dictionary.
  //!
  void reset() {
    if (_hasNonPodData) {
      for (auto &&data : _data) {
        RDValue::cleanup_rdvalue(data.val);
      }
    }
    DataType data;
    _data.swap(data);
  }

 private:
  friend class RDProps;
  friend void detail::restoreComputedProps(Dict &dict);

  template <typename T>
  void setValImpl(std::string_view key, const T &val, bool computed) {
    static_assert(!std::is_same_v<T, std::string_view>,
                  "T cannot be string_view");
    if (key.empty()) {
      throw ValueErrorException("Cannot set value with empty key");
    }
    auto it = std::find_if(_data.begin(), _data.end(),
                           [key](const Pair &item) { return item.key == key; });
    if (it == _data.end()) {
      _data.emplace_back(key, val);
      it = std::prev(_data.end());
    } else {
      // Reassigning a computed property keeps it computed until erased.
      computed |= detail::isComputed(it->val);
      it->cleanup();
      it->val = val;
    }
    _hasNonPodData |= it->val.needsCleanup();
    if (computed) {
      it->val.reserved_tag |= detail::computedFlag;
    }
  }

  void setValImpl(std::string_view key, const char *val, bool computed) {
    setValImpl(key, std::string(val), computed);
  }

  void clearComputed() {
    auto out = _data.begin();
    for (auto it = _data.begin(); it != _data.end(); ++it) {
      if (detail::isComputed(it->val)) {
        it->cleanup();
      } else {
        if (out != it) {
          *out = std::move(*it);
        }
        ++out;
      }
    }
    _data.erase(out, _data.end());
  }

  DataType _data{};            //!< the actual dictionary
  bool _hasNonPodData{false};  // if true, need a deep copy
                               //  (copy_rdvalue)
};

template <>
inline std::string Dict::getVal<std::string>(
    const std::string_view what) const {
  std::string res;
  getVal(what, res);
  return res;
}

// Utility class for holding a Dict::Pair
//  Dict::Pairs require containers for memory management
//  This utility class covers cleanup and copying
class PairHolder : public Dict::Pair {
 public:
  PairHolder() : Pair() {}

  explicit PairHolder(const PairHolder &p) : Pair(p.key) {
    copy_rdvalue(this->val, p.val);
  }

  explicit PairHolder(PairHolder &&p) : Pair(p.key) {
    this->val = p.val;
    p.val.type = RDTypeTag::EmptyTag;
  }

  explicit PairHolder(Dict::Pair &&p) : Pair(p.key) {
    this->val = p.val;
    p.val.type = RDTypeTag::EmptyTag;
  }

  ~PairHolder() { RDValue::cleanup_rdvalue(this->val); }
};
}  // namespace RDKit
#endif
