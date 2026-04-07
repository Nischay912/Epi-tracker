from Bio import Entrez, SeqIO
from io import StringIO
import streamlit as st

# SET EMAIL
Entrez.email = "nischaykumar.is23@bmsce.ac.in"

@st.cache_data(show_spinner=False)
def fetch_ncbi_sequence(accession_id):
    try:
        handle = Entrez.efetch(
            db="nucleotide",
            id=accession_id.strip(),
            rettype="fasta",
            retmode="text"
        )
        record = SeqIO.read(handle, "fasta")
        handle.close()
        return record
    except:
        return None


def parse_local_fasta(file):
    stringio = StringIO(file.getvalue().decode("utf-8"))
    return list(SeqIO.parse(stringio, "fasta"))


def calculate_gc_content(sequence):
    seq = str(sequence.seq).upper()
    gc = seq.count("G") + seq.count("C")
    return (gc / len(seq)) * 100 if len(seq) > 0 else 0


def analyze_mutations(reference, sample):
    mutations = []

    ref_dna = reference.seq
    samp_dna = sample.seq

    min_len = min(len(ref_dna), len(samp_dna))

    for i in range(min_len):

        if ref_dna[i] != samp_dna[i]:

            codon_start = (i // 3) * 3

            ref_codon = ref_dna[codon_start:codon_start+3]
            samp_codon = samp_dna[codon_start:codon_start+3]

            try:
                ref_aa = ref_codon.translate()
                mut_aa = samp_codon.translate()
            except:
                ref_aa, mut_aa = "-", "-"

            mutation_type = "Missense" if ref_aa != mut_aa else "Silent"

            mutations.append({
                "Sample ID": sample.id,
                "DNA Position": i + 1,
                "Ref Base": ref_dna[i],
                "Mut Base": samp_dna[i],
                "Protein Pos": (i // 3) + 1,
                "Ref AA": str(ref_aa),
                "Mut AA": str(mut_aa),
                "Type": mutation_type
            })

    return mutations