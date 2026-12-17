#pragma once
#include "DefinitionsBase.hpp"

#include <memory>
#include <string>
#include <vector>

namespace mrock::symbolic_operators {
struct LatticeCUT : public DefinitionsBase {
    virtual TermCollector hamiltonian() const override;
    virtual std::vector<WickOperatorTemplate> templates() const override;
    virtual std::vector<TermCollector> XP_basis() const override;
    virtual std::vector<TermCollector> STD_basis() const override;
    virtual std::vector<std::unique_ptr<WickSymmetry>> symmetries() const override;

    virtual std::string get_subfolder() const override;
};
}  // namespace mrock::symbolic_operators