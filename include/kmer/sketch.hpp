#pragma once

#include "kmer/types.hpp"

namespace kmer {

class Sketcher {
public:
    explicit Sketcher(SketchOptions options);

    // Returns 0 on success, non-zero otherwise.
    int Run() const;

private:
    SketchOptions options_;
};

}  // namespace kmer

