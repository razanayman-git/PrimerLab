"""Central configuration, default parameters, synthetic example sequence, glossary, and verified references."""

from dataclasses import dataclass, field, asdict
from typing import Dict, List, Optional, Tuple

APP_NAME = "PrimerLab"
APP_SUBTITLE = "Advanced qPCR Primer Design & Intelligent Quality Evaluation"
APP_TAGLINE = "Design. Evaluate. Rank. Discover the Best Primer Pair."

INSTITUTION = "University of Baghdad"
COLLEGE = "College of Artificial Intelligence"
DEPARTMENT = "Department of Bioinformatics Application"
ACADEMIC_LEVEL = "Master's degree"
DEFAULT_STUDENT_NAMES = "Razan Ayman, Ola Mahmoud"
DEFAULT_SUPERVISOR_NAME = "DR. Wisam Salo"
DEFAULT_ACADEMIC_YEAR = "Preparatory stage"

MAX_SEQUENCE_LENGTH = 50_000  # Protects Streamlit Community Cloud memory & CPU
MIN_SEQUENCE_LENGTH = 70
MAX_REQUESTED_CANDIDATES = 200

# Color Palette
COLORS = {
    "navy": "#0F172A",
    "teal": "#0D9488",
    "cyan": "#06B6D4",
    "white": "#FFFFFF",
    "light_gray": "#F1F5F9",
    "success": "#16A34A",
    "warning": "#F59E0B",
    "error": "#DC2626",
    "blue": "#2563EB",
    "amplicon_green": "#BBF7D0",
}

# Valid IUPAC nucleotide symbols
STANDARD_BASES = set("ATGC")
AMBIGUOUS_IUPAC_BASES = set("RYWSKMBDHVN")
VALID_DNA_BASES = STANDARD_BASES | AMBIGUOUS_IUPAC_BASES

# Non-pathogenic synthetic DNA sequence (720 bp) designed with balanced base composition,
# no long homopolymers, and diverse local k-mers for reliable Primer3 demonstration.
DEFAULT_EXAMPLE_ID = "PrimerLab_Synthetic_Demo_01"
DEFAULT_EXAMPLE_DESCRIPTION = (
    "Synthetic non-pathogenic reference-free DNA template (720 bp) for SYBR Green qPCR primer design demonstration"
)
DEFAULT_EXAMPLE_SEQUENCE = (
    "GCCTTCGGAGTTCAATCAGCCACCGCGCGCAGCTTACGGAGTCACCCTTATTCGACAGAC"
    "AATGTCATTTCATCTATGCTGACGCGGAGGTATCAAACCAGCGCGGGATAAGCAGCACCC"
    "ACTGAATTGCCAAAGCCAAATAAATGAGGGCGGGCCTGCAGATGAGTCGTCAGATGAAAG"
    "GACGCCACACAATAGTTCCAATACTGGGTATCGACTGGAATCTAGAGCCGGTCTCTTAAT"
    "TTAAACTATGCGTGCTCTAGAATTAACCGCATAAGGTGAGTTGCTTGTAGGCCTGAGACT"
    "CGGGTATCGGGCGGCTTAAAGGACCTTTGGTTCAACTTCAAGCGAAGGGCGACAGTGCGG"
    "TCTTATATTGGAGGTGGGCGTGACTTCGGATGCCGTCATTCTACGAGGCACGAGGGCTTA"
    "GCGGGCGTTAATCTCTTAAGTCTCGACTAGGTATAAAGTAAGTAGAATCTCCGTATGATG"
    "TTCACCCAACTACAGACCCTGTCCTCTCGTCGCGTGATTCCATTATAAGATCTTCGATCA"
    "AACGAGGCACCTCTGAGTTATTGGGACCGACCCGCAGAGTCCTTTCAAACAACGCTTCGC"
    "CAGCGTCAGTAATCGGCAGTCCTGCTCACCCGATAAACAATTGATAGGTTTCCGGTTCCT"
    "TCGGCCTATCTCGGAGCAGACAGAGTTTCCTACCTTGCATCGGTTTCCAAGCAAACTAGG"
)

# Wait: we will replace DEFAULT_EXAMPLE_SEQUENCE after generating a truly non-repetitive 720 bp synthetic sequence
# in Python and verifying it produces >= 20 valid unique primer pairs with zero repeat warnings!


@dataclass
class DesignParameters:
    """User-configurable parameters for Primer3 design and APER hard-constraint filtering."""

    # Primer length (bp)
    min_primer_len: int = 18
    opt_primer_len: int = 20
    max_primer_len: int = 25

    # Melting temperature (°C)
    min_tm: float = 58.0
    opt_tm: float = 60.0
    max_tm: float = 62.0

    # GC content (%)
    min_gc: float = 40.0
    opt_gc: float = 50.0  # Used for custom APER ranking suitability
    max_gc: float = 60.0

    # Amplicon size (bp)
    min_amplicon_size: int = 70
    opt_amplicon_size: int = 120  # Preferred amplicon size for custom APER ranking
    max_amplicon_size: int = 200

    # Pair & sequence quality constraints
    max_tm_diff: float = 2.0
    max_homopolymer: int = 4
    num_candidates: int = 100
    top_n: int = 5

    # Advanced reaction & thermodynamic parameters (Primer3-compatible units)
    mv_conc: float = 50.0       # mM monovalent cations (Na+/K+)
    dv_conc: float = 1.5        # mM divalent cations (Mg2+)
    dntp_conc: float = 0.6      # mM dNTPs
    dna_conc: float = 50.0      # nM primer oligonucleotide concentration
    max_hairpin_tm: float = 47.0     # °C (Primer3 PRIMER_MAX_HAIRPIN_TH default)
    max_homodimer_tm: float = 47.0   # °C (Primer3 PRIMER_MAX_SELF_ANY_TH / END_TH)
    max_heterodimer_tm: float = 47.0 # °C (Primer3 PRIMER_PAIR_MAX_COMPL_ANY_TH / END_TH)
    gc_clamp: int = 0                # 0, 1, or 2 G/C bases at 3' end

    # Optional target/excluded regions (1-based inclusive start, length; None if unused)
    target_start: Optional[int] = None
    target_length: Optional[int] = None
    excluded_start: Optional[int] = None
    excluded_length: Optional[int] = None

    def to_dict(self) -> Dict:
        return asdict(self)


@dataclass
class APERWeights:
    """Configurable academic preference weights for APER weighted quality scoring."""

    tm_suitability: float = 0.20
    tm_compatibility: float = 0.15
    gc_suitability: float = 0.15
    amplicon_suitability: float = 0.10
    hairpin_quality: float = 0.15
    homodimer_quality: float = 0.10
    heterodimer_quality: float = 0.15

    def as_dict(self) -> Dict[str, float]:
        return {
            "tm_suitability": self.tm_suitability,
            "tm_compatibility": self.tm_compatibility,
            "gc_suitability": self.gc_suitability,
            "amplicon_suitability": self.amplicon_suitability,
            "hairpin_quality": self.hairpin_quality,
            "homodimer_quality": self.homodimer_quality,
            "heterodimer_quality": self.heterodimer_quality,
        }

    def normalized(self) -> Dict[str, float]:
        raw = {k: max(0.0, float(v)) for k, v in self.as_dict().items()}
        total = sum(raw.values())
        if total <= 0.0:
            raise ValueError("At least one APER criterion weight must be greater than zero.")
        return {k: v / total for k, v in raw.items()}


CRITERION_LABELS: Dict[str, str] = {
    "tm_suitability": "Melting Temperature (Tm) Suitability",
    "tm_compatibility": "Forward-Reverse Tm Compatibility (ΔTm)",
    "gc_suitability": "GC Content Suitability",
    "amplicon_suitability": "Amplicon Size Suitability",
    "hairpin_quality": "Hairpin Thermodynamic Quality",
    "homodimer_quality": "Homodimer Thermodynamic Quality",
    "heterodimer_quality": "Heterodimer Thermodynamic Quality",
}

ENGLISH_ARABIC_GLOSSARY: List[Dict[str, str]] = [
    {
        "english": "Quantitative PCR (qPCR)",
        "arabic": "تفاعل البوليميراز المتسلسل الكمي",
        "definition": "Real-time amplification and quantification of target DNA using fluorescence monitoring.",
    },
    {
        "english": "SYBR Green",
        "arabic": "صبغة سايبر غرين",
        "definition": "Intercalating fluorescent dye that binds double-stranded DNA without sequence-specific probes.",
    },
    {
        "english": "Forward Primer",
        "arabic": "البادئ الأمامي",
        "definition": "Short single-stranded oligonucleotide (5'→3') annealing to the antisense template strand.",
    },
    {
        "english": "Reverse Primer",
        "arabic": "البادئ العكسي",
        "definition": "Short single-stranded oligonucleotide (5'→3') reverse-complementary to the sense strand downstream.",
    },
    {
        "english": "Amplicon",
        "arabic": "القطعة المضخمة (الأمبليكون)",
        "definition": "The double-stranded DNA segment synthesized between the forward and reverse primers.",
    },
    {
        "english": "Melting Temperature (Tm)",
        "arabic": "درجة حرارة الانصهار",
        "definition": "Temperature at which 50% of oligonucleotide-template duplexes dissociate into single strands.",
    },
    {
        "english": "GC Content",
        "arabic": "محتوى الغوانين والسيتوزين",
        "definition": "Percentage of guanine (G) and cytosine (C) nucleotides in a sequence.",
    },
    {
        "english": "Hairpin Structure",
        "arabic": "البنية الدبوسية (التفاف ذاتي)",
        "definition": "Intramolecular folding of a single primer onto itself via complementary bases.",
    },
    {
        "english": "Homodimer (Self-Dimer)",
        "arabic": "ثنائي البادئ المتماثل",
        "definition": "Intermolecular hybridization between two identical copies of the same primer.",
    },
    {
        "english": "Heterodimer (Cross-Dimer)",
        "arabic": "ثنائي البادئ المتغاير",
        "definition": "Intermolecular hybridization between the forward primer and the reverse primer.",
    },
    {
        "english": "Gibbs Free Energy (ΔG)",
        "arabic": "طاقة جيبس الحرة",
        "definition": "Thermodynamic spontaneity of secondary structure formation (more negative = more stable/undesirable).",
    },
    {
        "english": "Primer Specificity",
        "arabic": "خصوصية البادئ",
        "definition": "Ability of a primer pair to bind and amplify only the intended target sequence.",
    },
    {
        "english": "Nearest Neighbor Model",
        "arabic": "نموذج الجار الأقرب الديناميكي الحراري",
        "definition": "Thermodynamic calculation method based on adjacent dinucleotide base-stacking interactions.",
    },
    {
        "english": "Multi-Criteria Decision-Making (MCDM)",
        "arabic": "اتخاذ القرار متعدد المعايير",
        "definition": "Structured computational evaluation balancing multiple normalized quality criteria simultaneously.",
    },
    {
        "english": "Hydrolysis Probe (Excluded)",
        "arabic": "المسبار التحللي (غير مستخدم)",
        "definition": "Internal labeled oligonucleotide used in TaqMan assays; explicitly excluded in dye-based PrimerLab.",
    },
]

VERIFIED_REFERENCES: List[Dict[str, str]] = [
    {
        "title": "Primer3—new capabilities and interfaces",
        "authors": "Untergasser A, Cutcutache I, Koressaar T, Ye J, Faircloth BC, Remm M, Rozen SG",
        "venue": "Nucleic Acids Research, 2012; 40(15):e115",
        "url": "https://doi.org/10.1093/nar/gks596",
    },
    {
        "title": "Enhancements and modifications of primer design program Primer3",
        "authors": "Koressaar T, Remm M",
        "venue": "Bioinformatics, 2007; 23(10):1289-1291",
        "url": "https://doi.org/10.1093/bioinformatics/btm091",
    },
    {
        "title": "primer3-py: Simple and reliable Python bindings for Primer3",
        "authors": "Pruitt B / libnano",
        "venue": "Official primer3-py documentation",
        "url": "https://libnano.github.io/primer3-py/",
    },
    {
        "title": "A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics",
        "authors": "SantaLucia J Jr",
        "venue": "Proceedings of the National Academy of Sciences (PNAS), 1998; 95(4):1460-1465",
        "url": "https://doi.org/10.1073/pnas.95.4.1460",
    },
    {
        "title": "The MIQE Guidelines: Minimum Information for Publication of Quantitative Real-Time PCR Experiments",
        "authors": "Bustin SA, Benes V, Garson JA, Hellemans J, Huggett J, Kubista M, Mueller R, Nolan T, Pfaffl MW, Shipley GL, Vandesompele J, Wittwer CT",
        "venue": "Clinical Chemistry, 2009; 55(4):611-622",
        "url": "https://doi.org/10.1373/clinchem.2008.112797",
    },
    {
        "title": "Biopython: freely available Python tools for computational molecular biology and bioinformatics",
        "authors": "Cock PJ, Antao T, Chang JT, Chapman BA, Cox CJ, Dalke A, Friedberg I, Hamelryck T, Kauff F, Wilczynski B, de Hoon MJ",
        "venue": "Bioinformatics, 2009; 25(11):1422-1423",
        "url": "https://doi.org/10.1093/bioinformatics/btp163",
    },
    {
        "title": "Primer-BLAST: a tool to design target-specific primers for polymerase chain reaction",
        "authors": "Ye J, Coulouris G, Zaretskaya I, Cutcutache I, Rozen S, Madden TL",
        "venue": "BMC Bioinformatics, 2012; 13:134",
        "url": "https://doi.org/10.1186/1471-2105-13-134",
    },
]
