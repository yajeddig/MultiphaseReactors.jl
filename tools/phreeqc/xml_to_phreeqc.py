# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Convert a Thermoddem XML export into a PHREEQC database file.

The output follows the layout of the PHREEQC files distributed by Thermoddem
(ThermoBridge converter). The blocks LLNL_AQUEOUS_MODEL_PARAMETERS and
NAMED_EXPRESSIONS are copied from a reference PHREEQC file of the same database, because
the XML export does not hold all of their content (CO2 coefficients).

The constants are written with all their digits, so that PHREEQC and the Julia package
use exactly the same log K(T) polynomials and ion size parameters.

Usage:
    python xml_to_phreeqc.py XML REFERENCE_DAT OUTPUT_DAT
"""

import sys
import xml.etree.ElementTree as ET

import math

AQUEOUS_SECTIONS = ("EspecesPrimaires", "EspecesSecondaires", "EspecesAqueusesAutres")
# The XML export gives the constants of the gases for a pressure in bar. PHREEQC works
# in atm: K(atm) = K(bar) * 1.01325 for a dissolution reaction gas -> aqueous species.
BAR_TO_ATM_SHIFT = math.log10(1.01325)
PHASE_SECTIONS = ("Mineraux", "Gaz")
POLYNOMIAL_TAGS = ("Constante", "Coeff_T", "Coef_1sT", "Coef_LogT", "Coef_1sT2")
REFERENCE_TEMPERATURE = "25"


def text(node, tag):
    return (node.findtext(tag) or "").strip()


def number(value):
    """Shortest decimal string that reads back as the same float."""
    return repr(float(value))


def coefficient(value):
    """Stoichiometric coefficient: three decimals when exact, all digits otherwise."""
    value = abs(float(value))
    return "%.3f" % value if round(value, 3) == value else repr(value)


def side(terms):
    return " + ".join(coefficient(nu) + name for name, nu in terms)


def reaction_terms(node):
    terms = [(c.get("Nom").strip(), float(c.get("stoechio")))
             for c in node.find("ReactionChimique")]
    reactants = [(n, nu) for n, nu in terms if nu < 0]
    products = [(n, nu) for n, nu in terms if nu > 0]
    return reactants, products


def thermo_lines(node, shift=0.0):
    """log_k, delta_h and -analytic lines of a species or phase.

    `shift` is added to log K at every temperature (change of pressure unit for gases).
    """
    lines = []
    points = node.find("CalculLogK/Points")
    log_k = "0.0"
    if points is not None:
        for point in points:
            if point.get("temperature").strip() == REFERENCE_TEMPERATURE:
                log_k = number(float(point.get("value")) + shift)
    lines.append("     log_k     " + log_k)
    enthalpy = node.find("HR")
    if enthalpy is not None and enthalpy.get("value") not in (None, ""):
        lines.append("     delta_h  %s     #kJ/mol" % number(float(enthalpy.get("value")) / 1000.0))
    polynomial = node.find("CalculLogK/Polynome")
    if polynomial is not None:
        values = [number(polynomial.findtext(tag)) for tag in POLYNOMIAL_TAGS]
        values[0] = number(float(values[0]) + shift)
        lines.append("     -analytic " + "  ".join(values))
    return lines


def reference_blocks(path):
    """Text from LLNL_AQUEOUS_MODEL_PARAMETERS up to SOLUTION_MASTER_SPECIES."""
    with open(path, encoding="utf-8-sig") as stream:
        lines = [line.rstrip("\r\n") for line in stream]
    start = lines.index("LLNL_AQUEOUS_MODEL_PARAMETERS")
    stop = lines.index("SOLUTION_MASTER_SPECIES")
    return lines[start:stop]


def master_species(root):
    lines = ["SOLUTION_MASTER_SPECIES", "",
             "#element      species       alk           gfw_formula   element_gfw"]
    seen = set()
    for section in AQUEOUS_SECTIONS[:2]:
        for node in root.find(section):
            element = text(node, "ELEMENT_PHREEQC")
            if not element or element in seen:
                continue
            seen.add(element)
            species = text(node, "FormuleChimique")
            alkalinity = text(node, "Alk") or "0"
            formula = text(node, "GFW_Formula") or "0"
            weight = text(node, "Element_GFW") or "0"
            lines.append("%-13s %-14s %-12s %-13s %s" % (element, species, alkalinity, formula, weight))
    return lines


def solution_species(root):
    lines = ["SOLUTION_SPECIES", ""]
    seen = set()
    for section in AQUEOUS_SECTIONS:
        for node in root.find(section):
            name = text(node, "Nom")
            reactants, products = reaction_terms(node)
            if name in seen or any(n not in seen and section == "EspecesPrimaires" and n != name
                                   for n, _ in reactants + products):
                continue    # duplicate entry or pseudo-species
            seen.add(name)
            if section == "EspecesPrimaires":
                lines.append("%s%s     = %s" % (coefficient(1), name, name))
            else:
                right = " + ".join([name] + [coefficient(nu) + n for n, nu in products])
                lines.append("%s  = %s" % (side(reactants), right))
            size = node.find("RayonIonique")
            if size is not None and size.get("value") not in (None, ""):
                lines.append("     -llnl_gamma " + number(size.get("value")))
            if section == "EspecesPrimaires":
                lines.append("     log_k     0.000")
            else:
                lines.extend(thermo_lines(node))
            lines.append("")
    return lines


def phases(root):
    lines = ["PHASES", ""]
    seen = set()
    for section in PHASE_SECTIONS:
        for node in root.find(section):
            name = text(node, "Nom")
            if name in seen:
                continue
            seen.add(name)
            reactants, products = reaction_terms(node)
            left = " + ".join([text(node, "FormuleChimique")] + [coefficient(nu) + n for n, nu in reactants])
            lines.append(name)
            lines.append("%s = %s" % (left, side(products)))
            lines.extend(thermo_lines(node, BAR_TO_ATM_SHIFT if section == "Gaz" else 0.0))
            lines.append("")
    return lines


def convert(xml_path, reference_path, output_path):
    root = ET.parse(xml_path).getroot()
    source = root.find("Source")
    header = [
        "# PHREEQC database",
        "# Generated from the Thermoddem XML export by tools/phreeqc/xml_to_phreeqc.py",
        "# Database: %s, version %s, created %s" % (
            text(source, "Origine"), text(source, "Version_BDD"), text(source, "Date_Creation")),
        "# Source: Thermoddem, BRGM, https://thermoddem.brgm.fr (Licence Ouverte Etalab 2.0)",
        "# Gases: log K shifted by log10(1.01325), from bar (XML export) to atm (PHREEQC).",
        "# LLNL_AQUEOUS_MODEL_PARAMETERS and NAMED_EXPRESSIONS copied from the PHREEQC file",
        "# distributed by Thermoddem for the same database version.",
        "",
    ]
    blocks = [header, reference_blocks(reference_path), master_species(root), [""],
              solution_species(root), phases(root), ["END"]]
    with open(output_path, "w", encoding="utf-8", newline="\n") as stream:
        for block in blocks:
            stream.write("\n".join(block) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    convert(*sys.argv[1:4])
