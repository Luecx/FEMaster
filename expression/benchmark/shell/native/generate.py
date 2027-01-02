#!/usr/bin/env python3
"""Extract the selected numerical methods verbatim from a FEMaster checkout.

Only model/section plumbing is adapted: a constant section law and cached
reference geometry replace the production Model/Field/material-history path.
"""
import argparse
import pathlib
import re
import subprocess

parser = argparse.ArgumentParser()
parser.add_argument("checkout", type=pathlib.Path)
parser.add_argument("output", type=pathlib.Path)
args = parser.parse_args()
shell = args.checkout / "src/model/shell"
def read(name):
    return (shell / name).read_text()

# Lexically balance braces, ignoring C++ comments and quoted literals.
tokens = re.compile(r'//[^\n]*|/\*[\s\S]*?\*/|"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|[{}]')
def body_end(s, pos):
    depth = 0
    for m in tokens.finditer(s, pos):
        t = m.group()
        if t == "{":
            depth += 1
        elif t == "}":
            depth -= 1
            if depth == 0:
                return m.end()
    raise ValueError("unbalanced function")

def method(s, name, template=True):
    match = re.search(re.escape(name) + r"\s*\(", s)
    if not match:
        raise ValueError(name)
    start = s.rfind("template<Index N>", 0, match.start()) if template else s.rfind("\n", 0, match.start()) + 1
    # The opening body brace follows the parameter list.
    brace = s.index("{",match.end())
    return s[start:body_end(s,brace)]

head = read("frt_shell.h")
types = head[head.index("    static constexpr Index num_nodes"):head.index("    // Persistent curved-reference geometry belonging")]
kin = read("frt_shell_kinematics.inl")
assembly = read("frt_shell_assembly.inl")
derivatives = read("frt_shell_derivatives.inl")
derivatives = derivatives[derivatives.index("namespace fem::model {"):]
transform = kin[kin.index("namespace {"):kin.index("} // namespace\n") + len("} // namespace")]
state = method(kin, "FRTShell<N>::current_state_from_displacement")
init = method(kin, "FRTShell<N>::init_evaluation")
a = init.index("    // Initialize the configuration-independent drilling modulus")
b = init.index("    if (with_strain) {",a)
# The benchmark uses the same fixed C and drill modulus at every evaluation.
# Preserve workspace preparation, SO(3), tying and IP computation verbatim.
init = init[:a] + """    if (with_B) {
        for (Index ip = 0; ip < num_ip; ++ip)
            workspace.ip_drill_stiffness[ip] = ref.ip_points[ip].drill_stiffness_base;
    }
""" + init[b:]
kin_methods = [method(kin,"FRTShell<N>::"+n) for n in
               ["compute_natural_strain","director_deskew_natural_transform","transform_strain_to_local"]]
assembly_methods = [method(assembly,"FRTShell<N>::"+n) for n in
                    ["assemble_material_stiffness","add_weighted_natural_hessian","assemble_geometric_stiffness",
                     "assemble_internal_force","assemble_drill_stabilization"]]
topology = [method(read("frt_shell_s4.cpp"),"FRTShellS4::"+n,False) for n in
            ["apply_mitc_natural","pull_back_mitc_resultants"]]
commit = subprocess.check_output(["git","-C",str(args.checkout),"rev-parse","HEAD"],text=True).strip()
out = f"// Extracted from FEMaster {commit}\n" + """#pragma once
#include "core/types_eig.h"
#include "core/logging.h"
#include "math/so3.h"
#include "continuum/generalized/shell_generalized_strain.h"
#include <array>
#include <mutex>
#include <vector>
#include <cmath>

namespace fem::model {

enum class FieldDomain { NODE };
struct Field {
    FieldDomain domain = FieldDomain::NODE;
    const Precision* data;
    Index components() const { return 6; }
    Vec6 row_vec6(Index i) const { return Eigen::Map<const Vec6>(data+6*i); }
};

template<Index N>
struct FRTShell {
""" + types + """
    ReferenceData ref;
    std::array<Index,N> node_ids;
    Mat8 constitutive;
    const ReferenceData& reference_data() const { return ref; }
    virtual ~FRTShell() = default;
    virtual void apply_mitc_natural(const EvaluationData&, const ReferencePoint&, Vec8&, Mat8x6N*) const=0;
    virtual void pull_back_mitc_resultants(const ReferencePoint&, const Vec8&, Vec8&, Span<Vec8>) const=0;
    CurrentState current_state_from_displacement(const Field&) const;
    void compute_natural_strain(const EvaluationData&,const ReferencePoint&,Vec8&,Mat8x6N*) const;
    Mat8 director_deskew_natural_transform(const ReferencePoint&) const;
    void transform_strain_to_local(const ReferencePoint&,Vec8&,Mat8x6N*) const;
    EvaluationData init_evaluation(const CurrentState&,const Field*,bool,bool,bool,bool,bool) const;
    void compute_material_resultants(EvaluationData& data) const {
        for (Index i=0;i<data.ip_strain.size();++i) {
            data.ip_resultants[i].noalias()=constitutive*data.ip_strain[i];
            data.ip_tangent[i]=constitutive;
        }
    }
    void assemble_material_stiffness(const EvaluationData&,Mat6N&) const;
    void add_weighted_natural_hessian(const EvaluationData&,const ReferencePoint&,const Vec8&,Mat6N&) const;
    void assemble_geometric_stiffness(const EvaluationData&,Mat6N&) const;
    void assemble_internal_force(const EvaluationData&,Vec6N&) const;
    void assemble_drill_stabilization(const EvaluationData&,Mat6N*,Vec6N*) const;
};
struct FRTShellS4 : FRTShell<4> {
    void apply_mitc_natural(const EvaluationData&, const ReferencePoint&, Vec8&, Mat8x6N*) const override;
    void pull_back_mitc_resultants(const ReferencePoint&, const Vec8&, Vec8&, Span<Vec8>) const override;
};
}
""" + derivatives + "\nnamespace fem::model {\n" + transform + "\n" + state + "\n" + "\n".join(kin_methods + [init] + assembly_methods + topology) + "\n}\n"
args.output.parent.mkdir(exist_ok=True,parents=True)
args.output.write_text(out)
print(commit)
