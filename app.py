import streamlit as st
import pandas as pd
import altair as alt
import core_biology as bio

st.set_page_config(page_title="Epi-Tracker", layout="wide", page_icon="🧬")

st.title("🧬 Epi-Tracker: Live Viral Mutation Analysis Dashboard")
st.caption("Data sourced from NCBI • Analysis based on sequence comparison")

st.markdown("""
### 🔬 Real-Time Viral Genome Analysis  
Detects mutations at DNA & protein level using live or uploaded data.
""")

# ---------- SIDEBAR ----------
st.sidebar.header("📡 Input Data")

ref_id = st.sidebar.text_input("Reference ID", value="NC_045512.2")

sample_ids = st.sidebar.text_area(
    "Sample IDs (one per line)",
    value="MT576556\nMT123290\nMT019529"
)

st.sidebar.divider()

uploaded_file = st.sidebar.file_uploader("Upload FASTA", type=["fasta"])

st.sidebar.divider()

filter_type = st.sidebar.selectbox("Filter Mutation", ["All", "Missense", "Silent"])

search_pos = st.sidebar.number_input("🔍 Search DNA Position", min_value=1, step=1)

# ---------- DATA FETCH ----------
reference_seq = None
sample_seqs = []

if ref_id and sample_ids:
    with st.spinner("Fetching sequences..."):
        reference_seq = bio.fetch_ncbi_sequence(ref_id)

        for s in sample_ids.split("\n"):
            if s.strip():
                seq = bio.fetch_ncbi_sequence(s)
                if seq:
                    sample_seqs.append(seq)

elif uploaded_file:
    sequences = bio.parse_local_fasta(uploaded_file)
    if len(sequences) >= 2:
        reference_seq = sequences[0]
        sample_seqs = sequences[1:]

# ---------- MAIN ----------
if reference_seq and sample_seqs:

    st.success(
        f"Reference: {reference_seq.id} | Length: {len(reference_seq)} bp | GC: {bio.calculate_gc_content(reference_seq):.2f}%"
    )

    all_mutations = []

    for sample in sample_seqs:
        all_mutations.extend(bio.analyze_mutations(reference_seq, sample))

    if all_mutations:

        df = pd.DataFrame(all_mutations)

        if filter_type != "All":
            df = df[df["Type"] == filter_type]

        total = len(df)
        missense = len(df[df["Type"] == "Missense"])
        silent = len(df[df["Type"] == "Silent"])

        # ---------- KPI ----------
        col1, col2, col3 = st.columns(3)
        col1.metric("Total Mutations", total)
        col2.metric("Missense", missense)
        col3.metric("Silent", silent)

        # ---------- SEVERITY ----------
        severity = (missense * 2 + silent) / total if total else 0

        st.subheader("⚠️ Mutation Severity")
        st.metric("Score", f"{severity:.2f}")

        if severity > 1.5:
            st.warning("High severity → many protein-changing mutations")
        elif severity > 1.2:
            st.info("Moderate severity")
        else:
            st.success("Low severity → mostly silent mutations")

        # ---------- MUTATION MAP ----------
        st.subheader("🧬 Mutation Map")

        df_sample = df.sample(n=min(150, len(df)))

        chart = alt.Chart(df_sample).mark_circle(size=70).encode(
            x='DNA Position:Q',
            y='Sample ID:N',
            color=alt.Color(
                'Type:N',
                scale=alt.Scale(
                    domain=['Silent', 'Missense'],
                    range=['#00e676', '#ff1744']
                )
            ),
            tooltip=['DNA Position', 'Type', 'Sample ID']
        ).interactive()

        st.altair_chart(chart, use_container_width=True)

        # ---------- HOTSPOTS ----------
        st.subheader("🔥 Mutation Hotspots")

        df["bin"] = pd.cut(df["DNA Position"], bins=15)

        hotspot = df.groupby("bin").size().reset_index(name="Count")

        hotspot["Range"] = hotspot["bin"].apply(
            lambda x: f"{int(x.left)}–{int(x.right)}"
        )

        chart_hotspot = alt.Chart(hotspot).mark_bar().encode(
            x=alt.X("Range:N", title="Genome Range", sort=None),
            y="Count:Q",
            tooltip=["Range", "Count"]
        )

        st.altair_chart(chart_hotspot, use_container_width=True)

        # ---------- TOP POSITIONS ----------
        st.subheader("📍 Top Mutation Positions")
        st.bar_chart(df["DNA Position"].value_counts().head(10))

        # ---------- SAMPLE COMPARISON ----------
        st.subheader("🧪 Mutations per Sample")
        st.bar_chart(df["Sample ID"].value_counts())

        # ---------- SEARCH ----------
        if search_pos:
            st.subheader(f"🔍 Position {search_pos}")
            result = df[df["DNA Position"] == search_pos]

            if not result.empty:
                st.dataframe(result)
            else:
                closest = df.iloc[(df["DNA Position"] - search_pos).abs().argsort()[:1]]
                st.info("No exact mutation. Closest mutation:")
                st.dataframe(closest)

        # ---------- REGION ----------
        def region(pos):
            if 21563 <= pos <= 25384:
                return "Spike Protein"
            elif 26245 <= pos <= 26472:
                return "Envelope (E)"
            elif 26523 <= pos <= 27191:
                return "Membrane (M)"
            elif 28274 <= pos <= 29533:
                return "Nucleocapsid (N)"
            elif 13468 <= pos <= 21555:
                return "ORF1b"
            elif 266 <= pos <= 13483:
                return "ORF1a"
            else:
                return "Intergenic/Other"

        df["Region"] = df["DNA Position"].apply(region)

        st.subheader("🧬 Mutations by Region")

        region_counts = df["Region"].value_counts().reset_index()
        region_counts.columns = ["Region", "Count"]
        region_counts["Percentage"] = (region_counts["Count"] / total) * 100

        st.bar_chart(region_counts.set_index("Region")["Count"])
        st.dataframe(region_counts)

        # ---------- MUTATION TYPE DISTRIBUTION ----------
        st.subheader("🧬 Mutation Type Distribution")
        st.bar_chart(df["Type"].value_counts())

        # ---------- INTERPRETATION ----------
        st.subheader("🧠 Interpretation")

        if missense / total > 0.8:
            st.warning("High protein-changing mutations → possible functional impact")
        elif total < 50:
            st.success("Genome stable")
        else:
            st.info("Moderate mutation activity")

        # ---------- TABLE ----------
        st.subheader("📋 Data")
        st.dataframe(df.head(200))

        # ---------- DOWNLOAD ----------
        st.download_button("Download CSV", df.to_csv(index=False).encode("utf-8"))

    else:
        st.info("No mutations found")

else:
    st.info("Enter valid input")