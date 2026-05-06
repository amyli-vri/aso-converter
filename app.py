"""
ASO Nomenclature Converter — Streamlit App
Converts between IDT and Synoligo ASO sequence notation.
Supports: PS backbone (*), 2'-MOE, 2'-OMe, LNA (Affinity Plus), 5-methylcytosine
"""

import io
import streamlit as st
import pandas as pd
from converter import (
    idt_to_synoligo,
    synoligo_to_idt,
    get_token_table,
    validate_roundtrip,
    ConversionError,
)

# ── Page config ──────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="ASO Nomenclature Converter",
    page_icon="🧬",
    layout="wide",
)

# ── Custom CSS ────────────────────────────────────────────────────────────────
st.markdown("""
<style>
    .main { max-width: 1100px; }
    .stTextArea textarea {
        font-family: 'Courier New', monospace;
        font-size: 14px;
    }
    .output-box {
        background: #f0f4f8;
        border: 1px solid #c8d6e5;
        border-radius: 6px;
        padding: 14px 16px;
        font-family: 'Courier New', monospace;
        font-size: 15px;
        word-break: break-all;
        line-height: 1.7;
        min-height: 60px;
    }
    .warning-box {
        background: #fff8e1;
        border-left: 4px solid #f9a825;
        padding: 8px 12px;
        border-radius: 4px;
        font-size: 13px;
    }
</style>
""", unsafe_allow_html=True)

# ── Header ────────────────────────────────────────────────────────────────────
st.title("🧬 ASO Nomenclature Converter")
st.markdown(
    "Convert antisense oligonucleotide sequences between **IDT** and **Synoligo** notation. "
    "Supports PS backbone, 2′-MOE, 2′-OMe, LNA (Affinity Plus), and 5-methylcytosine. "
    "All sequences are written **5′→3′**."
)

st.divider()

# ── Example sequences ─────────────────────────────────────────────────────────
EXAMPLES = {
    "IDT — 5-10-5 MOE gapmer (PS throughout)": (
        "/52MOErT/*/i2MOErC/*/i2MOErC/*/i2MOErT/*/i2MOErG/*"
        "C*G*A*A*A*T*G*T*C*C*"
        "/i2MOErA/*/i2MOErT/*/i2MOErC/*/i2MOErG/*/32MOErT/",
        "IDT"
    ),
    "IDT — 3-10-3 LNA gapmer (PS throughout)": (
        "+C*+T*+G*C*G*A*A*A*T*G*T*C*C*+A*+T*+C",
        "IDT"
    ),
    "IDT — Mixed MOE/OMe gapmer with 5mC": (
        "/52MOErT/*/i2MOErC/*/i2MOErC/*/i2MOErT/*"
        "/5Me-dC/*G*A*A*A*T*G*T*/5Me-dC/*C*"
        "/i2MOErA/*/i2MOErT/*/i2MOErC/*/32MOErT/",
        "IDT"
    ),
    "IDT — 2'-OMe steric blocker (PS ends)": (
        "mU*mC*mC*mU*mG*C*G*A*A*A*T*G*T*C*C*mA*mU*mC*mG*mU",
        "IDT"
    ),
    "Synoligo — 5-10-5 MOE gapmer (PS throughout)": (
        "(moeT)*(moeC)*(moeC)*(moeT)*(moeG)*"
        "C*G*A*A*A*T*G*T*C*C*"
        "(moeA)*(moeT)*(moeC)*(moeG)*(moeT)",
        "Synoligo"
    ),
    "Synoligo — 3-10-3 LNA gapmer (PS throughout)": (
        "(LNA-C)*(LNA-T)*(LNA-G)*C*G*A*A*A*T*G*T*C*C*(LNA-A)*(LNA-T)*(LNA-C)",
        "Synoligo"
    ),
    "Synoligo — 5mC in gap + MOE wings": (
        "(moeT)*(moeC)*(moeC)*(moeT)*"
        "(5Me-dC)*G*A*A*A*T*G*T*(5Me-dC)*C*"
        "(moeA)*(moeT)*(moeC)*(moeT)",
        "Synoligo"
    ),
}

# ── Tabs ──────────────────────────────────────────────────────────────────────
tab_single, tab_bulk, tab_ref = st.tabs(["Single Sequence", "Bulk Excel", "Notation Reference"])


# ════════════════════════════════════════════════════════════════════════════════
# TAB 1 — Single sequence
# ════════════════════════════════════════════════════════════════════════════════
with tab_single:
    col_left, col_right = st.columns([1, 1], gap="large")

    with col_left:
        st.subheader("Input")

        direction = st.radio(
            "Conversion direction",
            ["IDT → Synoligo", "Synoligo → IDT"],
            horizontal=True,
        )
        source_fmt = "IDT" if direction.startswith("IDT") else "Synoligo"
        target_fmt = "Synoligo" if source_fmt == "IDT" else "IDT"

        example_names = ["— load an example —"] + list(EXAMPLES.keys())
        chosen_example = st.selectbox("Load example sequence", example_names)

        default_seq = ""
        if chosen_example != "— load an example —":
            ex_seq, ex_fmt = EXAMPLES[chosen_example]
            default_seq = ex_seq
            if ex_fmt != source_fmt:
                st.info(f"ℹ️ This example is in **{ex_fmt}** format — switching direction automatically.")
                source_fmt = ex_fmt
                target_fmt = "Synoligo" if source_fmt == "IDT" else "IDT"

        input_seq = st.text_area(
            f"Enter {source_fmt} sequence (5′→3′)",
            value=default_seq,
            height=130,
            placeholder=(
                "IDT example:  /52MOErT/*/i2MOErC/*/i2MOErG/*C*G*A*T*/32MOErT/\n"
                "Synoligo example:  (moeT)*(moeC)*(moeG)*C*G*A*T*(moeT)"
            ),
        )

        convert_btn = st.button("⚡ Convert", type="primary", use_container_width=True)

    with col_right:
        st.subheader("Output")

        if convert_btn and input_seq.strip():
            if source_fmt == "IDT":
                result, warnings = idt_to_synoligo(input_seq)
                conv_error = None
            else:
                try:
                    result, warnings = synoligo_to_idt(input_seq)
                    conv_error = None
                except ConversionError as e:
                    result, warnings, conv_error = "", [], str(e)

            st.markdown(f"**{source_fmt} → {target_fmt}**")

            if conv_error:
                st.error(f"❌ Cannot convert to IDT: {conv_error}")
            else:
                st.markdown(f'<div class="output-box">{result}</div>', unsafe_allow_html=True)
                st.code(result, language=None)

                if warnings:
                    st.markdown("**⚠️ Warnings**")
                    for w in warnings:
                        st.markdown(f'<div class="warning-box">⚠️ {w}</div>', unsafe_allow_html=True)

                rt = validate_roundtrip(input_seq, source_fmt)
                if rt["match"]:
                    st.success("✅ Round-trip check passed — conversion is lossless.")
                else:
                    st.warning(
                        "⚠️ Round-trip check: the re-converted sequence differs from the original. "
                        "This may indicate unsupported modifications or positional MOE code differences."
                    )
                    with st.expander("Show round-trip details"):
                        st.text(f"Original:   {rt['original']}")
                        st.text(f"Converted:  {rt['converted']}")
                        st.text(f"Round-trip: {rt['roundtrip']}")

        elif convert_btn:
            st.info("Please enter a sequence to convert.")
        else:
            st.markdown(
                '<div class="output-box" style="color:#aaa;">Converted sequence will appear here…</div>',
                unsafe_allow_html=True,
            )

    if convert_btn and input_seq.strip():
        st.divider()
        st.subheader("Residue Breakdown")
        rows, _ = get_token_table(input_seq, source_fmt)
        if rows:
            df = pd.DataFrame(rows)
            st.dataframe(df, use_container_width=True, hide_index=True)


# ════════════════════════════════════════════════════════════════════════════════
# TAB 2 — Bulk Excel
# ════════════════════════════════════════════════════════════════════════════════
with tab_bulk:
    st.subheader("Bulk Conversion — Excel Upload")
    st.markdown(
        "Upload an Excel file with **`synoligo_sequence`** and/or **`idt_sequence`** columns. "
        "Each row is auto-detected: if `synoligo_sequence` is filled it is converted to IDT, "
        "and if `idt_sequence` is filled it is converted to Synoligo. "
        "All other columns are preserved. The completed file is available for download."
    )

    uploaded = st.file_uploader("Upload Excel file (.xlsx)", type=["xlsx"])

    if uploaded:
        df_raw = pd.read_excel(uploaded)
        st.markdown(f"**Preview** — {len(df_raw)} rows, {len(df_raw.columns)} columns")
        st.dataframe(df_raw.head(10), use_container_width=True, hide_index=True)

        # Detect columns (case-insensitive)
        col_map = {c.lower().strip(): c for c in df_raw.columns}
        syno_col = col_map.get("synoligo_sequence")
        idt_col  = col_map.get("idt_sequence")

        if not syno_col and not idt_col:
            st.error(
                "Could not find `synoligo_sequence` or `idt_sequence` columns. "
                "Please check your column names and re-upload."
            )
        else:
            if st.button("⚡ Convert All", type="primary"):
                df_out = df_raw.copy()

                # Ensure both columns exist in output
                if syno_col and syno_col not in df_out.columns:
                    df_out[syno_col] = ""
                if idt_col and idt_col not in df_out.columns:
                    df_out[idt_col] = ""
                if syno_col is None:
                    syno_col = "synoligo_sequence"
                    df_out[syno_col] = ""
                if idt_col is None:
                    idt_col = "idt_sequence"
                    df_out[idt_col] = ""

                # Add a warnings column
                df_out["conversion_warnings"] = ""

                n_syno_to_idt = 0
                n_idt_to_syno = 0
                n_skipped     = 0
                all_warnings  = []

                progress = st.progress(0, text="Converting…")

                for idx, row in df_raw.iterrows():
                    syno_val = row.get(syno_col, "") if syno_col in df_raw.columns else ""
                    idt_val  = row.get(idt_col,  "") if idt_col  in df_raw.columns else ""

                    has_syno = isinstance(syno_val, str) and syno_val.strip() not in ("", "nan")
                    has_idt  = isinstance(idt_val,  str) and idt_val.strip()  not in ("", "nan")

                    row_warnings = []

                    if has_syno and not has_idt:
                        # Synoligo → IDT
                        try:
                            converted, warns = synoligo_to_idt(syno_val.strip())
                            df_out.at[idx, idt_col] = converted
                            row_warnings = warns
                        except ConversionError as e:
                            df_out.at[idx, idt_col] = "CONVERSION ERROR"
                            row_warnings = [f"Cannot convert to IDT: {e}"]
                        n_syno_to_idt += 1

                    elif has_idt and not has_syno:
                        # IDT → Synoligo
                        converted, warns = idt_to_synoligo(idt_val.strip())
                        df_out.at[idx, syno_col] = converted
                        row_warnings = warns
                        n_idt_to_syno += 1

                    elif has_syno and has_idt:
                        # Both filled — skip, just note it
                        row_warnings = ["Both columns already filled — skipped."]
                        n_skipped += 1

                    else:
                        n_skipped += 1

                    if row_warnings:
                        df_out.at[idx, "conversion_warnings"] = "; ".join(row_warnings)
                        all_warnings.extend(row_warnings)

                    progress.progress(
                        (idx + 1) / len(df_raw),
                        text=f"Converting row {idx + 1} of {len(df_raw)}…"
                    )

                progress.empty()

                # Summary
                st.success(
                    f"Done! "
                    f"**{n_syno_to_idt}** Synoligo→IDT, "
                    f"**{n_idt_to_syno}** IDT→Synoligo, "
                    f"**{n_skipped}** skipped."
                )

                if all_warnings:
                    with st.expander(f"⚠️ {len(all_warnings)} warning(s) — click to expand"):
                        for w in all_warnings:
                            st.markdown(f"- {w}")

                # Drop warnings column if empty
                if df_out["conversion_warnings"].eq("").all():
                    df_out = df_out.drop(columns=["conversion_warnings"])

                st.subheader("Result Preview")
                st.dataframe(df_out, use_container_width=True, hide_index=True)

                # Download button
                buf = io.BytesIO()
                df_out.to_excel(buf, index=False, engine="openpyxl")
                buf.seek(0)
                original_name = uploaded.name.replace(".xlsx", "")
                st.download_button(
                    label="⬇️ Download converted Excel",
                    data=buf,
                    file_name=f"{original_name}_converted.xlsx",
                    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    type="primary",
                    use_container_width=True,
                )


# ════════════════════════════════════════════════════════════════════════════════
# TAB 3 — Notation reference
# ════════════════════════════════════════════════════════════════════════════════
with tab_ref:
    st.subheader("Modification codes (5′→3′)")

    ref_data = {
        "Modification": [
            "Plain DNA (A/C/G/T)",
            "Phosphorothioate (PS) backbone",
            "5-Methylcytosine — 5′ end",
            "5-Methylcytosine — internal",
            "5-Methylcytosine — 3′ end",
            "2′-OMe A/C/G/T/U",
            "2′-MOE A (5′ / internal / 3′)",
            "2′-MOE C (5′ / internal / 3′)",
            "2′-MOE G (5′ / internal / 3′)",
            "2′-MOE T (5′ / internal / 3′)",
            "LNA / Affinity Plus A",
            "LNA / Affinity Plus C",
            "LNA / Affinity Plus G",
            "LNA / Affinity Plus T",
            "5Me-LNA-C",
            "5Me-MOE-C",
            "2′-Fluoro A (5′ / internal / 3′)",
            "2′-Fluoro C (5′ / internal / 3′)",
            "2′-Fluoro G (5′ / internal / 3′)",
            "2′-Fluoro U (5′ / internal / 3′)",
            "Inverted T (5′ end)",
            "Inverted T (3′ end)",
            "cEt / FANA / GNA / TNA / UNA / PMO",
            "Inverted A / C / G",
            "Covalent linkage (^)",
        ],
        "IDT Code": [
            "A / C / G / T",
            "* (after residue)",
            "/5Me-dC/",
            "/iMe-dC/",
            "/3Me-dC/",
            "mA / mC / mG / mT / mU",
            "/52MOErA/ / /i2MOErA/ / /32MOErA/",
            "/52MOErC/ / /i2MOErC/ / /32MOErC/",
            "/52MOErG/ / /i2MOErG/ / /32MOErG/",
            "/52MOErT/ / /i2MOErT/ / /32MOErT/",
            "+A", "+C", "+G", "+T",
            "+C  (no distinct IDT code)",
            "/i2MOErC/  (no distinct IDT code)",
            "/52FA/ / /i2FA/ / /32FA/",
            "/52FC/ / /i2FC/ / /32FC/",
            "/52FG/ / /i2FG/ / /32FG/",
            "/52FU/ / /i2FU/ / /32FU/",
            "/5InvddT/",
            "/3InvdT/",
            "NO IDT CODE — hard fail",
            "NO IDT CODE — hard fail",
            "NO IDT CODE — hard fail",
        ],
        "Synoligo Code": [
            "A / C / G / T",
            "* (after residue)",
            "(5Me-dC)",
            "(5Me-dC)",
            "(5Me-dC)",
            "mA / mC / mG / mT / mU",
            "(moeA)", "(moeC)", "(moeG)", "(moeT)",
            "(LNA-A)", "(LNA-C)", "(LNA-G)", "(LNA-T)",
            "(5Me-LNA-C)",
            "(5Me-moeC)",
            "fA", "fC", "fG", "fU",
            "(Inv-T)",
            "(Inv-T)",
            "(cetN) / (FANA-N) / (GNA-N) / (TNA-N) / (UNA-N) / (PMO-N)",
            "(Inv-A) / (Inv-C) / (Inv-G)",
            "^",
        ],
        "Convertible?": [
            "✅", "✅", "✅", "✅", "✅", "✅",
            "✅", "✅", "✅", "✅",
            "✅", "✅", "✅", "✅",
            "✅ (lossy)", "✅ (lossy)",
            "✅", "✅", "✅", "✅",
            "✅", "✅",
            "❌ hard fail",
            "❌ hard fail",
            "❌ hard fail",
        ],
    }

    st.dataframe(pd.DataFrame(ref_data), use_container_width=True, hide_index=True)

    st.markdown("""
**Key differences between IDT and Synoligo notation:**

| Feature | IDT | Synoligo |
|---|---|---|
| 2′-MOE | Positional: `/52MOErX/`, `/i2MOErX/`, `/32MOErX/` | Single code: `(moeX)` |
| 5mC | Positional: `/5Me-dC/`, `/iMe-dC/`, `/3Me-dC/` | Single code: `(5Me-dC)` |
| LNA | `+X` | `(LNA-X)` |
| 2′-Fluoro | Positional: `/52FX/`, `/i2FX/`, `/32FX/` (A/C/G/U) | `fX` (no parentheses) |
| 2′-OMe | `mX` | `mX` — **identical** |
| PS backbone | `*` after residue | `*` after residue — **identical** |
| Inverted T | `/5InvddT/` (5′) or `/3InvdT/` (3′) | `(Inv-T)` |
| 5Me-LNA-C | No distinct code → `+C` | `(5Me-LNA-C)` |
| 5Me-MOE-C | No distinct code → `/i2MOErC/` | `(5Me-moeC)` |

**Hard-fail modifications (Synoligo → IDT only):** `(cetN)`, `(FANA-N)`, `(GNA-N)`, `(TNA-N)`, `(UNA-N)`, `(PMO-N)`, `(Inv-A/C/G)`, `^`
These modifications have no IDT ordering code and will produce an error rather than a silent wrong result.
""")

# ── Footer ────────────────────────────────────────────────────────────────────
st.divider()
st.caption(
    "IDT notation based on IDT ordering guide for custom ASOs. "
    "Synoligo notation based on the Synoligo Mod List. "
    "All sequences 5′→3′. For therapeutic/clinical use, always verify with your vendor."
)
