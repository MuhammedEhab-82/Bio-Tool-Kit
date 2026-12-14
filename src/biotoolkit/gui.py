
import tkinter as tk
from tkinter import filedialog, messagebox
from pathlib import Path
from .lab1_dna import parse_fasta, gc_content, find_sites
from .lab2_ops import digest
from .lab5_motif_score import profile, consensus, score, info_content, greedy_motif_search
from .lab7_rearrangements import simple_reversal_sort
# =========================================================
# BIOKIT | MODERN SCIENTIFIC INTERFACE
# =========================================================

C = {
    "bg": "#101820", "sidebar": "#17232D", "surface": "#1D2B36",
    "surface2": "#263744", "surface3": "#344956", "border": "#3A4D59",
    "mint": "#70D6C2", "mint_dark": "#397F76", "blue": "#91BCEB",
    "blue_dark": "#355F87", "gold": "#E1C58A", "green": "#A5D5A9",
    "pink": "#D8A4C3", "text": "#F1F6F6", "muted": "#B0BEC5",
    "dim": "#8ED4F5",
}

FONT = "Segoe UI"


class BioKitGUI:

    def __init__(self, root):
        self.root = root
        self.root.title("BioKit | Bioinformatics Toolkit")
        self.root.geometry("1400x900")
        self.root.minsize(1120, 740)
        self.root.configure(bg=C["bg"])

        self.current_page = "Overview"
        self.fasta_path = None
        self.fasta_records = []
        self.nav_buttons = {}
        self.content = None

        self.build_layout()
        self.show_page("Overview")

    # =====================================================
    # GENERAL HELPERS
    # =====================================================

    def label(self, parent, text, size=10, color=None,
              bold=False, bg=None):
        return tk.Label(
            parent,
            text=text,
            font=(FONT, size, "bold" if bold else "normal"),
            fg=color or C["text"],
            bg=bg or parent["bg"],
            anchor="w"
        )

    def separator(self, parent, color=None):
        tk.Frame(
            parent,
            bg=color or C["border"],
            height=1
        ).pack(fill="x")

    def make_button(self, parent, text, command,
                    primary=False, small=False):

        return tk.Button(
            parent,
            text=text,
            command=command,
            font=(FONT, 9 if small else 10, "bold"),
            bg=C["mint"] if primary else C["surface2"],
            fg=C["bg"] if primary else C["text"],
            activebackground=C["mint"],
            activeforeground=C["bg"],
            relief="flat",
            bd=0,
            padx=15 if small else 19,
            pady=8 if small else 11,
            cursor="hand2"
        )

    def make_card(self, parent, bg=None):
        return tk.Frame(
            parent,
            bg=bg or C["surface"],
            highlightthickness=1,
            highlightbackground=C["border"]
        )

    def clear_content(self):
        if self.content:
            for widget in self.content.winfo_children():
                widget.destroy()

    # =====================================================
    # MAIN LAYOUT
    # =====================================================

    def build_layout(self):

        # Single-window layout: the dashboard and each tool share one workspace.
        self.main = tk.Frame(self.root, bg=C["bg"])
        self.main.pack(fill="both", expand=True)

        self.build_header()

        self.content_area = tk.Frame(self.main, bg=C["bg"])
        self.content_area.pack(fill="both", expand=True)

        self.content_canvas = tk.Canvas(
            self.content_area,
            bg=C["bg"],
            highlightthickness=0,
            borderwidth=0
        )
        self.content_canvas.pack(side="left", fill="both", expand=True)

        self.content_scrollbar = tk.Scrollbar(
            self.content_area,
            orient="vertical",
            command=self.content_canvas.yview
        )
        self.content_scrollbar.pack(side="right", fill="y")
        self.content_canvas.configure(yscrollcommand=self.content_scrollbar.set)

        self.content = tk.Frame(self.content_canvas, bg=C["bg"])
        self.content_window = self.content_canvas.create_window(
            (30, 5), window=self.content, anchor="nw"
        )

        self.content.bind("<Configure>", self.update_scroll_region)
        self.content_canvas.bind("<Configure>", self.resize_content)
        self.content_canvas.bind_all("<MouseWheel>", self.on_mousewheel)

    def update_scroll_region(self, event=None):
        self.content_canvas.configure(
            scrollregion=self.content_canvas.bbox("all")
        )

    def resize_content(self, event):
        self.content_canvas.itemconfigure(
            self.content_window, width=max(1, event.width - 60)
        )

    def on_mousewheel(self, event):
        if self.content_canvas.winfo_exists():
            self.content_canvas.yview_scroll(
                int(-1 * (event.delta / 120)), "units"
            )

    # =====================================================
    # HEADER AND IN-PAGE NAVIGATION
    # =====================================================

    def build_header(self):
        header = tk.Frame(self.main, bg=C["bg"], height=76)
        header.pack(fill="x", padx=30, pady=(12, 4))
        header.pack_propagate(False)

        left_header = tk.Frame(header, bg=C["bg"])
        left_header.pack(side="left", fill="y")

        self.back_button = self.make_button(
            left_header, "←  Overview",
            lambda: self.show_page("Overview"),
            small=True
        )
        self.page_title = self.label(
            left_header, "BioKit", 19, C["text"], True
        )
        self.page_title.pack(side="left", anchor="center")
        self.label(
            header, "BIOINFORMATICS TOOLKIT", 8, C["muted"], True
        ).pack(side="right", anchor="center")

    def show_page(self, page):
        self.current_page = page
        self.clear_content()
        self.content_canvas.yview_moveto(0)

        if page == "Overview":
            self.back_button.pack_forget()
            self.page_title.config(text="BioKit")
            self.build_dashboard()
        else:
            self.back_button.pack(side="left", padx=(0, 16), anchor="center")
            self.page_title.config(text=page)
            self.build_visualization_page(page)

    # =====================================================
    # DNA HERO ARTWORK
    # =====================================================


    # =====================================================
    # DASHBOARD
    # =====================================================

    def build_dashboard(self):
        heading = self.make_card(self.content)
        heading.pack(fill="x", pady=(0, 14))
        self.label(heading, "DNA Sequence Analysis", 18, C["text"], True).pack(
            anchor="w", padx=18, pady=(17, 4)
        )
        self.label(
            heading,
            "Load a FASTA file, review its sequences, then choose an analysis tool.",
            9, C["muted"]
        ).pack(anchor="w", padx=18, pady=(0, 17))
        self.build_upload()
        self.build_simple_modules()



    # =====================================================
    # STATISTICS
    # =====================================================


    # =====================================================
    # FILE UPLOAD
    # =====================================================

    def build_upload(self):
        panel = self.make_card(self.content)
        panel.pack(fill="x", pady=(0, 14))
        self.label(panel, "Import FASTA File", 12, C["text"], True).pack(
            anchor="w", padx=16, pady=(14, 4)
        )
        self.label(panel, "Supported formats: .fasta, .fa, .fna", 8, C["muted"]).pack(
            anchor="w", padx=16, pady=(0, 10)
        )
        row = tk.Frame(panel, bg=C["surface"])
        row.pack(fill="x", padx=16, pady=(0, 12))
        self.make_button(row, "Browse Files", self.select_fasta, primary=True, small=True).pack(
            side="left"
        )
        self.file_label = self.label(row, "No file selected", 9, C["muted"])
        self.file_label.pack(side="left", padx=12)
        self.sequence_summary = tk.Frame(panel, bg=C["surface"])
        if self.fasta_path is not None and self.fasta_records:
            self.file_label.config(text=f"✓  {self.fasta_path.name}", fg=C["green"])
            self.render_sequence_summary()




    def build_simple_modules(self):
        section = self.make_card(self.content)
        section.pack(fill="x", pady=(0, 16))
        self.label(section, "Analysis Tools", 12, C["text"], True).pack(
            anchor="w", padx=16, pady=(14, 10)
        )

        tools = [
            ("Restriction Map", "Restriction enzyme sites and DNA fragments", "scissors"),
            ("GC Analysis", "GC content in sliding windows", "chart"),
            ("Motif Logo", "Motif discovery and nucleotide profile", "motif"),
            ("Permutation", "Reversal sorting visualization", "permutation")
        ]
        grid = tk.Frame(section, bg=C["surface"])
        grid.pack(fill="x", padx=12, pady=(0, 12))

        for index, (name, description, _kind) in enumerate(tools):
            row, col = divmod(index, 2)
            card = tk.Frame(
                grid, bg=C["surface2"], padx=16, pady=15,
                cursor="hand2", highlightthickness=1,
                highlightbackground=C["border"]
            )
            card.grid(row=row, column=col, sticky="nsew", padx=4, pady=4)

            title = tk.Label(
                card, text=name, font=(FONT, 11, "bold"),
                fg=C["mint"], bg=C["surface2"], anchor="w",
                cursor="hand2"
            )
            title.pack(anchor="w")
            detail = tk.Label(
                card, text=description, font=(FONT, 9),
                fg=C["muted"], bg=C["surface2"], anchor="w",
                cursor="hand2"
            )
            detail.pack(anchor="w", pady=(6, 0))

            # Make the entire card, not a small button, the click target.
            for widget in (card, title, detail):
                widget.bind(
                    "<Button-1>",
                    lambda _event, target=name: self.show_page(target)
                )
                widget.bind(
                    "<Enter>",
                    lambda _event, target=card: target.configure(
                        bg=C["surface3"], highlightbackground=C["mint"]
                    )
                )
                widget.bind(
                    "<Leave>",
                    lambda _event, target=card: target.configure(
                        bg=C["surface2"], highlightbackground=C["border"]
                    )
                )

        grid.columnconfigure(0, weight=1)
        grid.columnconfigure(1, weight=1)

    def select_fasta(self):

        path = filedialog.askopenfilename(
            title="Select FASTA File",
            filetypes=[
                ("FASTA Files", "*.fasta *.fa *.fna"),
                ("All Files", "*.*")
            ]
        )

        if not path:
            return

        try:
            file_path = Path(path)
            fasta_text = file_path.read_text(encoding="utf-8")
            records = list(parse_fasta(fasta_text).items())

            if not records:
                raise ValueError("No FASTA records found.")

        except (OSError, UnicodeError, ValueError) as error:
            from tkinter import messagebox

            messagebox.showerror(
                "FASTA Import Error",
                f"Could not read the selected file:\\n\\n{error}"
            )
            return

        self.fasta_path = file_path
        self.fasta_records = records

        # The dataset lives in the application state, not in page widgets.
        # Refresh only the current page so the selected file remains visible.
        if self.current_page == "Overview":
            if hasattr(self, "file_label"):
                self.file_label.config(
                    text=f"✓  {file_path.name}",
                    fg=C["green"]
                )
            if hasattr(self, "sequence_summary"):
                self.render_sequence_summary()
        else:
            self.show_page(self.current_page)

    def render_sequence_summary(self):

        for widget in self.sequence_summary.winfo_children():
            widget.destroy()

        records = self.fasta_records
        if not records:
            self.sequence_summary.pack_forget()
            return

        total_bases = sum(len(sequence) for _, sequence in records)
        combined_sequence = "".join(sequence for _, sequence in records)
        overall_gc = gc_content(combined_sequence) * 100

        self.sequence_summary.pack(
            fill="x",
            padx=19,
            pady=(0, 15)
        )

        heading = tk.Frame(
            self.sequence_summary,
            bg=C["surface"]
        )
        heading.pack(fill="x", pady=(5, 12))

        self.label(
            heading, "SEQUENCE SUMMARY",
            9, C["mint"], True
        ).pack(side="left")

        self.label(
            heading, f"{len(records)} RECORDS",
            8, C["muted"], True
        ).pack(side="right")

        stats = tk.Frame(
            self.sequence_summary,
            bg=C["surface"]
        )
        stats.pack(fill="x")

        summary_data = [
            (str(len(records)), "SEQUENCES", C["mint"]),
            (f"{total_bases:,}", "TOTAL BASES", C["blue"]),
            (f"{overall_gc:.2f}%", "OVERALL GC", C["gold"]),
        ]

        for value, title, color in summary_data:
            card = tk.Frame(
                stats,
                bg=C["surface2"],
                padx=13,
                pady=11
            )
            card.pack(
                side="left",
                fill="both",
                expand=True,
                padx=(0, 8)
            )

            self.label(
                card, value, 17, color, True
            ).pack(anchor="w")

            self.label(
                card, title, 7, C["muted"], True
            ).pack(anchor="w", pady=(3, 0))

        self.label(
            self.sequence_summary,
            "SEQUENCE DETAILS",
            8, C["muted"], True
        ).pack(anchor="w", pady=(15, 7))

        for name, sequence in records:
            gc = gc_content(sequence) * 100

            row = tk.Frame(
                self.sequence_summary,
                bg=C["surface2"],
                padx=12,
                pady=9
            )
            row.pack(fill="x", pady=3)

            self.label(
                row, name, 9, C["text"], True
            ).pack(side="left")

            details = tk.Frame(
                row,
                bg=C["surface2"]
            )
            details.pack(side="right")

            self.label(
                details,
                f"{len(sequence):,} bp",
                8, C["blue"], True,
                bg=C["surface2"]
            ).pack(side="left", padx=10)

            self.label(
                details,
                f"GC {gc:.2f}%",
                8, C["mint"], True,
                bg=C["surface2"]
            ).pack(side="left")

    # =====================================================
    # MODULES
    # =====================================================



    # =====================================================
    # VISUALIZATION WORKSPACE
    # =====================================================

    def build_visualization_page(self, page):
        descriptions = {
            "Restriction Map": "Find enzyme recognition sites and view DNA fragments.",
            "GC Analysis": "Calculate GC percentage across sliding windows.",
            "Motif Logo": "Discover common motifs and compare nucleotide frequencies.",
            "Permutation": "View reversal sorting operations step by step."
        }
        intro = self.make_card(self.content)
        intro.pack(fill="x", pady=(0, 12))
        self.label(intro, page, 16, C["text"], True).pack(
            anchor="w", padx=16, pady=(14, 4)
        )
        self.label(intro, descriptions[page], 9, C["muted"]).pack(
            anchor="w", padx=16, pady=(0, 14)
        )
        workspace = self.make_card(self.content)
        workspace.pack(fill="both", expand=True)
        self.label(workspace, "ANALYSIS WORKSPACE", 8, C["muted"], True).pack(
            anchor="w", padx=16, pady=(14, 10)
        )
        if page == "Restriction Map":
            self.build_restriction_map_workspace(workspace)
        elif page == "GC Analysis":
            self.build_gc_analysis_workspace(workspace)
        elif page == "Motif Logo":
            self.build_motif_logo_workspace(workspace)
        elif page == "Permutation":
            self.build_permutation_workspace(workspace)
        footer = tk.Frame(self.content, bg=C["bg"])
        footer.pack(fill="x", pady=(10, 0))
        filename = self.fasta_path.name if self.fasta_path else "No file selected"
        self.label(footer, f"Input file: {filename}", 8, C["muted"]).pack(side="left")
        self.make_button(footer, "Choose FASTA File", self.select_fasta, small=True).pack(
            side="right"
        )


    def build_motif_logo_workspace(self, workspace):
        """Build a motif logo from the existing greedy motif-search algorithm."""
        controls = tk.Frame(workspace, bg=C["surface"])
        controls.pack(fill="x", padx=18, pady=(0, 12))

        self.label(
            controls, "MOTIF LENGTH (bp)", 8, C["muted"], True
        ).grid(row=0, column=0, sticky="w", pady=(0, 5))

        self.motif_length_var = tk.StringVar(value="4")
        length_spin = tk.Spinbox(
            controls, from_=1, to=1000000,
            textvariable=self.motif_length_var,
            bg="#0D1920", fg=C["text"],
            insertbackground=C["text"],
            buttonbackground=C["surface2"],
            relief="flat", width=10, font=(FONT, 10)
        )
        length_spin.grid(row=1, column=0, sticky="w", ipady=5)

        self.make_button(
            controls, "Find Motifs", self.update_motif_logo,
            primary=True, small=True
        ).grid(row=1, column=1, padx=(14, 0), sticky="w")

        self.label(
            controls,
            "Uses all sequences in the loaded FASTA file",
            8, C["muted"]
        ).grid(row=1, column=2, padx=(18, 0), sticky="w")

        controls.columnconfigure(2, weight=1)

        self.motif_status = self.label(workspace, "", 8, C["muted"])
        self.motif_status.pack(anchor="w", padx=19, pady=(0, 8))

        self.motif_canvas = tk.Canvas(
            workspace, height=350, bg="#0D1920",
            highlightthickness=1, highlightbackground=C["border"]
        )
        self.motif_canvas.pack(fill="x", padx=17, pady=(0, 12))
        self.motif_canvas.bind(
            "<Configure>", lambda _event: self.update_motif_logo()
        )

        self.motif_results = tk.Frame(workspace, bg=C["surface"])
        self.motif_results.pack(fill="x", padx=18, pady=(0, 17))
        self.update_motif_logo()

    def update_motif_logo(self):
        if not hasattr(self, "motif_canvas"):
            return

        canvas = self.motif_canvas
        if not self.fasta_records:
            canvas.delete("all")
            canvas.create_text(
                max(canvas.winfo_width(), 560) / 2, 150,
                text="Load a FASTA file to discover motifs.",
                fill=C["muted"], font=(FONT, 10)
            )
            self.motif_status.config(
                text="No DNA sequences loaded.", fg=C["gold"]
            )
            for widget in self.motif_results.winfo_children():
                widget.destroy()
            return

        try:
            motif_length = int(self.motif_length_var.get())
            dna = [sequence for _, sequence in self.fasta_records]
            if len(dna) < 2:
                raise ValueError(
                    "Greedy motif search requires at least two FASTA sequences."
                )
            if motif_length <= 0:
                raise ValueError("Motif length must be a positive integer.")
            if any(motif_length > len(sequence) for sequence in dna):
                shortest = min(len(sequence) for sequence in dna)
                raise ValueError(
                    f"Motif length ({motif_length}) exceeds the shortest sequence ({shortest} bp)."
                )

            motifs = greedy_motif_search(dna, motif_length)
            counts = profile(motifs)
            consensus_sequence = consensus(motifs)
            motif_score = score(motifs)
            information = [
                info_content([counts[base][i] for base in "ACGT"])
                for i in range(motif_length)
            ]
        except (ValueError, IndexError) as error:
            canvas.delete("all")
            canvas.create_text(
                max(canvas.winfo_width(), 560) / 2, 150,
                text="Motif logo unavailable",
                fill=C["gold"], font=(FONT, 11, "bold")
            )
            self.motif_status.config(text=str(error), fg=C["gold"])
            for widget in self.motif_results.winfo_children():
                widget.destroy()
            return

        self.motif_status.config(
            text=f"{len(motifs)} sequences  •  motif length {motif_length} bp  •  greedy motif search",
            fg=C["blue"]
        )
        self.draw_motif_logo(canvas, motifs, counts, information, consensus_sequence)
        self.render_motif_results(
            self.motif_results, motifs, consensus_sequence,
            motif_score, information, counts
        )

    def draw_motif_logo(self, canvas, motifs, counts, information, consensus_sequence):
        """Draw a frequency-weighted information-content logo on Tkinter Canvas."""
        canvas.delete("all")
        width = max(canvas.winfo_width(), 560)
        height = max(canvas.winfo_height(), 330)
        left, right = 62, width - 25
        top, bottom = 48, height - 82
        plot_width = max(1, right - left)
        plot_height = max(1, bottom - top)
        motif_length = len(consensus_sequence)
        column_width = plot_width / motif_length
        colors = {
            "A": C["mint"],
            "C": C["blue"],
            "G": C["gold"],
            "T": C["pink"],
        }

        canvas.create_text(
            left, 22, anchor="w", text="MOTIF SEQUENCE LOGO",
            fill=C["text"], font=(FONT, 10, "bold")
        )
        canvas.create_text(
            right, 22, anchor="e", text=f"{len(motifs)} MOTIFS  •  {motif_length} POSITIONS",
            fill=C["blue"], font=(FONT, 8, "bold")
        )

        # Information-content scale: 0 to 2 bits per aligned position.
        for bits in (0, 0.5, 1.0, 1.5, 2.0):
            y = bottom - (bits / 2.0) * plot_height
            canvas.create_line(
                left, y, right, y,
                fill=C["surface3"] if bits not in (0, 2.0) else C["dim"],
                dash=(2, 4) if bits not in (0, 2.0) else ()
            )
            canvas.create_text(
                left - 10, y, anchor="e", text=f"{bits:g}",
                fill=C["muted"], font=(FONT, 8)
            )

        canvas.create_text(
            17, (top + bottom) / 2, text="BITS", angle=90,
            fill=C["muted"], font=(FONT, 8, "bold")
        )

        for i in range(motif_length):
            center_x = left + (i + 0.5) * column_width
            total_bits = information[i]
            stack_y = bottom
            segments = []
            for base in "ACGT":
                frequency = counts[base][i] / len(motifs)
                segment_height = frequency * total_bits / 2.0 * plot_height
                if segment_height > 0:
                    segments.append((segment_height, base))

            # Smallest letter is placed at the bottom, largest at the top.
            for segment_height, base in sorted(segments):
                y1 = stack_y - segment_height
                if segment_height >= 10:
                    font_size = max(7, min(30, int(segment_height * 0.78)))
                    canvas.create_text(
                        center_x, (stack_y + y1) / 2,
                        text=base, fill=colors[base],
                        font=(FONT, font_size, "bold")
                    )
                else:
                    canvas.create_rectangle(
                        center_x - max(2, column_width * 0.16), y1,
                        center_x + max(2, column_width * 0.16), stack_y,
                        fill=colors[base], outline=""
                    )
                stack_y = y1

            canvas.create_text(
                center_x, bottom + 18, text=str(i + 1),
                fill=C["muted"], font=(FONT, 8)
            )
            canvas.create_text(
                center_x, bottom + 43, text=consensus_sequence[i],
                fill=C["text"], font=(FONT, 11, "bold")
            )

        canvas.create_text(
            (left + right) / 2, height - 13,
            text="Motif position (bp)  •  Consensus shown below each column",
            fill=C["muted"], font=(FONT, 8)
        )

    def render_motif_results(self, parent, motifs, consensus_sequence,
                             motif_score, information, counts):
        for widget in parent.winfo_children():
            widget.destroy()

        heading = tk.Frame(parent, bg=C["surface"])
        heading.pack(fill="x", pady=(0, 8))
        self.label(
            heading, "MOTIF ANALYSIS RESULTS", 8, C["gold"], True
        ).pack(side="left")
        self.label(
            heading, f"{len(motifs)} MOTIFS", 8, C["muted"], True
        ).pack(side="right")

        summary = tk.Frame(parent, bg=C["surface2"], padx=12, pady=11)
        summary.pack(fill="x")
        self.label(
            summary, f"Consensus: {consensus_sequence}   •   Motif Score: {motif_score}",
            10, C["text"], True, bg=C["surface2"]
        ).pack(anchor="w")
        self.label(
            summary,
            f"Average information content: {sum(information) / len(information):.3f} bits per position",
            8, C["blue"], True, bg=C["surface2"]
        ).pack(anchor="w", pady=(5, 8))

        for index, ((name, _sequence), motif) in enumerate(
            zip(self.fasta_records, motifs)
        ):
            row = tk.Frame(summary, bg=C["surface3"], padx=9, pady=7)
            row.pack(fill="x", pady=2)
            self.label(
                row, name, 8, C["muted"], True, bg=C["surface3"]
            ).pack(side="left")
            self.label(
                row, motif, 9, C["mint"], True, bg=C["surface3"]
            ).pack(side="right")

        # Per-position nucleotide profile: raw counts and percentages.
        profile_section = tk.Frame(parent, bg=C["surface"])
        profile_section.pack(fill="x", pady=(13, 0))

        self.label(
            profile_section, "POSITION PROFILE  /  COUNT (FREQUENCY)",
            8, C["blue"], True
        ).pack(anchor="w", pady=(0, 7))

        table = tk.Frame(
            profile_section,
            bg=C["border"],
            highlightthickness=1,
            highlightbackground=C["border"]
        )
        table.pack(fill="x")

        motif_count = len(motifs)
        motif_length = len(consensus_sequence)
        base_colors = {
            "A": C["mint"],
            "C": C["blue"],
            "G": C["gold"],
            "T": C["pink"],
        }

        # First column identifies the nucleotide; remaining columns are positions.
        tk.Label(
            table, text="BASE / POS.",
            font=(FONT, 8, "bold"),
            fg=C["muted"], bg=C["surface2"],
            padx=9, pady=7, anchor="w"
        ).grid(row=0, column=0, sticky="nsew", padx=1, pady=1)

        for position in range(motif_length):
            tk.Label(
                table, text=str(position + 1),
                font=(FONT, 8, "bold"),
                fg=C["text"], bg=C["surface2"],
                padx=5, pady=7, anchor="center"
            ).grid(row=0, column=position + 1, sticky="nsew", padx=1, pady=1)

        for row_index, base in enumerate("ACGT", start=1):
            tk.Label(
                table, text=base,
                font=(FONT, 9, "bold"),
                fg=base_colors[base], bg=C["surface2"],
                padx=9, pady=7, anchor="w"
            ).grid(row=row_index, column=0, sticky="nsew", padx=1, pady=1)

            for position in range(motif_length):
                count = counts[base][position]
                percentage = (count / motif_count) * 100 if motif_count else 0
                cell_bg = C["surface3"] if count else C["surface2"]
                tk.Label(
                    table,
                    text=f"{count}  ({percentage:.0f}%)",
                    font=(FONT, 8, "bold" if count else "normal"),
                    fg=base_colors[base] if count else C["dim"],
                    bg=cell_bg,
                    padx=5, pady=7, anchor="center"
                ).grid(
                    row=row_index, column=position + 1,
                    sticky="nsew", padx=1, pady=1
                )

        table.grid_columnconfigure(0, minsize=105, weight=1)
        for position in range(motif_length):
            table.grid_columnconfigure(position + 1, weight=1, uniform="motif_profile")

        legend = tk.Frame(parent, bg=C["surface"])
        legend.pack(fill="x", pady=(9, 0))
        for base, color in (
            ("A", C["mint"]), ("C", C["blue"]),
            ("G", C["gold"]), ("T", C["pink"])
        ):
            self.label(
                legend, f"{base}  ", 8, color, True
            ).pack(side="left", padx=(0, 10))

    def build_gc_analysis_workspace(self, workspace):
        """Build an interactive GC sliding-window plot from loaded FASTA records."""
        controls = tk.Frame(workspace, bg=C["surface"])
        controls.pack(fill="x", padx=18, pady=(0, 12))

        self.label(controls, "DNA SEQUENCE", 8, C["muted"], True).grid(
            row=0, column=0, sticky="w", padx=(0, 10), pady=(0, 5)
        )
        self.label(controls, "WINDOW SIZE (bp)", 8, C["muted"], True).grid(
            row=0, column=1, sticky="w", padx=(0, 10), pady=(0, 5)
        )
        self.label(controls, "STEP SIZE (bp)", 8, C["muted"], True).grid(
            row=0, column=2, sticky="w", pady=(0, 5)
        )

        choices = [f"{i}: {name}" for i, (name, _) in enumerate(self.fasta_records)]
        if not choices:
            choices = ["No FASTA loaded"]

        self.gc_sequence_var = tk.StringVar(value=choices[0])
        sequence_menu = tk.OptionMenu(
            controls, self.gc_sequence_var, *choices,
            command=lambda _value: self.update_gc_analysis()
        )
        sequence_menu.config(
            bg=C["surface2"], fg=C["text"], activebackground=C["surface3"],
            activeforeground=C["text"], relief="flat", highlightthickness=0,
            font=(FONT, 9), width=22
        )
        sequence_menu["menu"].config(
            bg=C["surface2"], fg=C["text"], activebackground=C["mint"],
            activeforeground=C["bg"], font=(FONT, 9)
        )
        sequence_menu.grid(row=1, column=0, sticky="ew", padx=(0, 12))

        self.gc_window_var = tk.StringVar(value="6")
        window_spin = tk.Spinbox(
            controls, from_=1, to=1000000, textvariable=self.gc_window_var,
            bg="#0D1920", fg=C["text"], insertbackground=C["text"],
            buttonbackground=C["surface2"], relief="flat", width=9,
            font=(FONT, 10)
        )
        window_spin.grid(row=1, column=1, sticky="w", padx=(0, 12), ipady=5)

        self.gc_step_var = tk.StringVar(value="1")
        step_spin = tk.Spinbox(
            controls, from_=1, to=1000000, textvariable=self.gc_step_var,
            bg="#0D1920", fg=C["text"], insertbackground=C["text"],
            buttonbackground=C["surface2"], relief="flat", width=9,
            font=(FONT, 10)
        )
        step_spin.grid(row=1, column=2, sticky="w", ipady=5)

        self.make_button(
            controls, "Analyze GC", self.update_gc_analysis,
            primary=True, small=True
        ).grid(row=1, column=3, padx=(14, 0), sticky="e")

        controls.columnconfigure(0, weight=2)
        controls.columnconfigure(1, weight=1)

        self.gc_status = self.label(workspace, "", 8, C["muted"])
        self.gc_status.pack(anchor="w", padx=19, pady=(0, 8))

        self.gc_canvas = tk.Canvas(
            workspace, height=330, bg="#0D1920",
            highlightthickness=1, highlightbackground=C["border"]
        )
        self.gc_canvas.pack(fill="x", padx=17, pady=(0, 12))
        self.gc_canvas.bind(
            "<Configure>", lambda _event: self.update_gc_analysis()
        )

        self.gc_results = tk.Frame(workspace, bg=C["surface"])
        self.gc_results.pack(fill="x", padx=18, pady=(0, 17))
        self.update_gc_analysis()

    def update_gc_analysis(self):
        if not hasattr(self, "gc_canvas"):
            return

        canvas = self.gc_canvas
        if not self.fasta_records:
            canvas.delete("all")
            canvas.create_text(
                max(canvas.winfo_width(), 500) / 2, 130,
                text="Load a FASTA file to analyze GC content.",
                fill=C["muted"], font=(FONT, 10)
            )
            self.gc_status.config(text="No DNA sequence loaded.", fg=C["gold"])
            for widget in self.gc_results.winfo_children():
                widget.destroy()
            return

        try:
            selected = self.gc_sequence_var.get()
            record_index = int(selected.split(":", 1)[0])
            name, sequence = self.fasta_records[record_index]
            window = int(self.gc_window_var.get())
            step = int(self.gc_step_var.get())
            if window <= 0:
                raise ValueError("Window size must be a positive integer.")
            if step <= 0:
                raise ValueError("Step size must be a positive integer.")
            if window > len(sequence):
                raise ValueError(
                    f"Window size ({window}) exceeds sequence length ({len(sequence)})."
                )

            points = []
            for start in range(0, len(sequence) - window + 1, step):
                fragment = sequence[start:start + window]
                gc_percent = gc_content(fragment) * 100
                points.append((start, start + window, gc_percent))
        except (ValueError, IndexError) as error:
            canvas.delete("all")
            self.gc_status.config(text=str(error), fg=C["gold"])
            for widget in self.gc_results.winfo_children():
                widget.destroy()
            return

        values = [value for _, _, value in points]
        average_gc = sum(values) / len(values)
        best_gc = max(value for _, _, value in points)
        best_windows = [point for point in points if abs(point[2] - best_gc) < 1e-9]
        self.gc_status.config(
            text=f"{name}  •  {len(sequence):,} bp  •  {len(points)} sliding window(s)",
            fg=C["blue"]
        )
        self.draw_gc_plot(canvas, sequence, points, window, best_windows)
        self.render_gc_results(
            self.gc_results, points, average_gc, best_windows, best_gc, window, step
        )

    def draw_gc_plot(self, canvas, sequence, points, window, best_windows):
        """Draw GC percentages for every sliding window using Tkinter Canvas."""
        canvas.delete("all")
        width = max(canvas.winfo_width(), 560)
        height = max(canvas.winfo_height(), 300)
        left, right = 68, width - 28
        top, bottom = 48, height - 72
        plot_w = max(1, right - left)
        plot_h = max(1, bottom - top)
        seq_len = len(sequence)

        canvas.create_text(
            left, 22, anchor="w", text="GC CONTENT BY SLIDING WINDOW",
            fill=C["text"], font=(FONT, 10, "bold")
        )
        canvas.create_text(
            right, 22, anchor="e", text=f"WINDOW  {window} bp",
            fill=C["blue"], font=(FONT, 8, "bold")
        )

        # Horizontal percentage grid and y-axis labels.
        for percent in (0, 20, 40, 60, 80, 100):
            y = bottom - (percent / 100) * plot_h
            canvas.create_line(
                left, y, right, y,
                fill=C["surface3"] if percent not in (0, 100) else C["dim"],
                width=1, dash=(2, 4) if percent not in (0, 100) else ()
            )
            canvas.create_text(
                left - 12, y, anchor="e", text=f"{percent}%",
                fill=C["muted"], font=(FONT, 8)
            )

        canvas.create_line(left, top, left, bottom, fill=C["muted"], width=1)
        canvas.create_line(left, bottom, right, bottom, fill=C["muted"], width=1)

        def x_at(start):
            if seq_len <= window:
                return left + plot_w / 2
            return left + (start / max(1, seq_len - window)) * plot_w

        coords = []
        for start, end, gc_percent in points:
            x = x_at(start)
            y = bottom - (gc_percent / 100) * plot_h
            coords.extend((x, y))

        # Connect window values, then draw clear data points.
        if len(points) > 1:
            canvas.create_line(
                *coords, fill=C["blue"], width=2.5, smooth=False
            )
        for index, (start, end, gc_percent) in enumerate(points):
            x = x_at(start)
            y = bottom - (gc_percent / 100) * plot_h
            radius = 4 if len(points) <= 45 else 2.5
            canvas.create_oval(
                x-radius, y-radius, x+radius, y+radius,
                fill=C["mint"], outline=C["bg"], width=1
            )

        # Position ticks use 1-based biological coordinates.
        tick_count = min(6, max(2, seq_len // max(window, 1)))
        for i in range(tick_count + 1):
            base = round(i * (seq_len - window) / tick_count) + 1
            x = x_at(base - 1)
            canvas.create_line(x, bottom, x, bottom + 5, fill=C["muted"])
            canvas.create_text(
                x, bottom + 19, text=str(base),
                fill=C["muted"], font=(FONT, 8)
            )

        canvas.create_text(
            (left + right) / 2, height - 22,
            text="Window start position (bp)",
            fill=C["muted"], font=(FONT, 8)
        )

        # Highlight every window tied for the maximum GC percentage.
        for best in best_windows:
            best_x = x_at(best[0])
            best_y = bottom - (best[2] / 100) * plot_h
            canvas.create_oval(
                best_x-6, best_y-6, best_x+6, best_y+6,
                outline=C["gold"], width=2
            )

        best_value = best_windows[0][2]
        canvas.create_text(
            right, top + 13,
            anchor="e",
            text=f"MAX {best_value:.1f}%  •  {len(best_windows)} window(s)",
            fill=C["gold"], font=(FONT, 8, "bold")
        )

    def render_gc_results(self, parent, points, average_gc, best_windows, best_gc, window, step):
        for widget in parent.winfo_children():
            widget.destroy()

        heading = tk.Frame(parent, bg=C["surface"])
        heading.pack(fill="x", pady=(0, 8))
        self.label(heading, "GC ANALYSIS RESULTS", 8, C["blue"], True).pack(side="left")
        self.label(
            heading, f"{len(points)} WINDOWS", 8, C["muted"], True
        ).pack(side="right")

        summary = tk.Frame(parent, bg=C["surface2"], padx=12, pady=11)
        summary.pack(fill="x")
        best_ranges = ", ".join(
            f"bp {start + 1}–{end}" for start, end, _ in best_windows
        )
        self.label(
            summary,
            f"Average GC: {average_gc:.2f}%   •   Highest GC: {best_gc:.2f}%",
            9, C["text"], True, bg=C["surface2"]
        ).pack(anchor="w")
        self.label(
            summary,
            f"Highest window(s): {best_ranges}   •   Window size: {window} bp   •   Step: {step} bp",
            8, C["blue"], True, bg=C["surface2"]
        ).pack(anchor="w", pady=(5, 0))
        values_text = "   |   ".join(
            f"{start + 1}–{end}: {gc_percent:.1f}%"
            for start, end, gc_percent in points[:12]
        )
        if len(points) > 12:
            values_text += f"   |   ... (+{len(points) - 12} more)"
        self.label(
            summary, "Window values: " + values_text,
            8, C["muted"], bg=C["surface2"]
        ).pack(anchor="w", pady=(5, 0))

    def build_permutation_workspace(self, workspace):
        """Create an interactive step viewer for the existing reversal-sort algorithm."""
        controls = tk.Frame(workspace, bg=C["surface"])
        controls.pack(fill="x", padx=18, pady=(0, 12))

        self.label(
            controls, "PERMUTATION (1..n)", 8, C["muted"], True
        ).grid(row=0, column=0, sticky="w", pady=(0, 5))

        self.permutation_input = tk.StringVar(value="3, 1, 4, 2")
        entry = tk.Entry(
            controls, textvariable=self.permutation_input,
            bg="#0D1920", fg=C["text"], insertbackground=C["text"],
            relief="flat", font=(FONT, 10), width=27
        )
        entry.grid(row=1, column=0, sticky="ew", ipady=8)

        self.make_button(
            controls, "Load File", self.load_permutation_file,
            small=True
        ).grid(row=1, column=1, padx=(10, 0))
        self.make_button(
            controls, "Generate Steps", self.generate_permutation_steps,
            primary=True, small=True
        ).grid(row=1, column=2, padx=(10, 0))
        controls.columnconfigure(3, weight=1)

        self.permutation_status = self.label(
            workspace, "Enter a permutation containing each number from 1 to n once.",
            8, C["muted"]
        )
        self.permutation_status.pack(anchor="w", padx=19, pady=(0, 9))

        self.permutation_canvas = tk.Canvas(
            workspace, height=270, bg="#0D1920",
            highlightthickness=1, highlightbackground=C["border"]
        )
        self.permutation_canvas.pack(fill="x", padx=17, pady=(0, 12))
        self.permutation_canvas.bind(
            "<Configure>", lambda _event: self.render_permutation_step()
        )

        navigation = tk.Frame(workspace, bg=C["surface"])
        navigation.pack(fill="x", padx=18, pady=(0, 10))
        self.permutation_prev = self.make_button(
            navigation, "← Previous", self.previous_permutation_step,
            small=True
        )
        self.permutation_prev.pack(side="left")
        self.permutation_next = self.make_button(
            navigation, "Next →", self.next_permutation_step,
            primary=True, small=True
        )
        self.permutation_next.pack(side="left", padx=(8, 0))
        self.permutation_step_label = self.label(
            navigation, "Step 0 / 0", 9, C["blue"], True
        )
        self.permutation_step_label.pack(side="right", padx=5)

        self.permutation_results = tk.Frame(workspace, bg=C["surface"])
        self.permutation_results.pack(fill="x", padx=18, pady=(0, 17))
        self.permutation_states = []
        self.permutation_operations = []
        self.permutation_step_index = 0
        self.generate_permutation_steps()

    def load_permutation_file(self):
        path = filedialog.askopenfilename(
            title="Select permutation file",
            filetypes=[("Text files", "*.txt"), ("All files", "*.*")]
        )
        if not path:
            return
        try:
            raw = Path(path).read_text(encoding="utf-8").strip()
            self.permutation_input.set(raw.replace("\n", " ").replace("\t", " "))
            self.generate_permutation_steps()
        except (OSError, UnicodeError) as error:
            messagebox.showerror("Permutation File Error", str(error))

    def generate_permutation_steps(self):
        """Validate input and build states using lab7's simple_reversal_sort."""
        try:
            raw = self.permutation_input.get().replace(",", " ")
            values = [int(token) for token in raw.split()]
            if not values:
                raise ValueError("Enter at least one integer.")
            operations = simple_reversal_sort(values)
        except ValueError as error:
            messagebox.showerror("Invalid Permutation", str(error))
            self.permutation_status.config(text=str(error), fg=C["gold"])
            return

        initial = tuple(values)
        self.permutation_operations = operations
        self.permutation_states = [initial] + [state for _, state in operations]
        self.permutation_step_index = 0
        self.permutation_status.config(
            text=f"{len(initial)} elements  •  {len(operations)} reversal operation(s)  •  1-based inclusive endpoints",
            fg=C["blue"]
        )
        self.render_permutation_step()
        self.render_permutation_results()

    def render_permutation_step(self):
        if not hasattr(self, "permutation_canvas"):
            return
        canvas = self.permutation_canvas
        canvas.delete("all")
        width = max(canvas.winfo_width(), 560)
        height = max(canvas.winfo_height(), 240)
        if not self.permutation_states:
            canvas.create_text(width / 2, height / 2, text="Enter a valid permutation.",
                               fill=C["muted"], font=(FONT, 10))
            return

        step = self.permutation_step_index
        state = self.permutation_states[step]
        operation = self.permutation_operations[step - 1] if step > 0 else None
        left, right = 42, width - 42
        count = len(state)
        gap = min(12, max(3, 150 // max(count, 1)))
        box_width = max(22, (right - left - gap * (count - 1)) / count)
        total_width = count * box_width + (count - 1) * gap
        x = (width - total_width) / 2
        y = 105

        canvas.create_text(24, 24, anchor="w", text="REVERSAL SORTING",
                           fill=C["text"], font=(FONT, 10, "bold"))
        canvas.create_text(width - 24, 24, anchor="e",
                           text=f"{count} ELEMENTS", fill=C["blue"],
                           font=(FONT, 8, "bold"))
        if operation:
            (start, end), _ = operation
            heading = f"Reverse positions {start}–{end} (1-based, inclusive)"
            highlight = (start - 1, end - 1)
        else:
            heading = "Initial permutation"
            highlight = None
        canvas.create_text(width / 2, 65, text=heading,
                           fill=C["mint"] if operation else C["muted"],
                           font=(FONT, 10, "bold"))

        for index, value in enumerate(state):
            x1 = x + index * (box_width + gap)
            x2 = x1 + box_width
            selected = highlight and highlight[0] <= index <= highlight[1]
            fill = C["blue_dark"] if selected else C["surface2"]
            outline = C["mint"] if selected else C["border"]
            canvas.create_rectangle(x1, y, x2, y + 62, fill=fill,
                                    outline=outline, width=2 if selected else 1)
            canvas.create_text((x1 + x2) / 2, y + 31, text=str(value),
                               fill=C["text"],
                               font=(FONT, max(8, min(15, int(box_width * .42))), "bold"))
            canvas.create_text((x1 + x2) / 2, y + 82, text=str(index + 1),
                               fill=C["muted"], font=(FONT, 8))

        canvas.create_text(width / 2, height - 25,
                           text="Highlighted cells are the segment reversed in this step.",
                           fill=C["dim"], font=(FONT, 8))
        self.permutation_step_label.config(
            text=f"Step {step} / {len(self.permutation_operations)}"
        )
        self.permutation_prev.config(state="normal" if step > 0 else "disabled")
        self.permutation_next.config(
            state="normal" if step < len(self.permutation_operations) else "disabled"
        )

    def render_permutation_results(self):
        for widget in self.permutation_results.winfo_children():
            widget.destroy()
        if not self.permutation_states:
            return
        total = len(self.permutation_operations)
        final_state = self.permutation_states[-1]
        summary = tk.Frame(self.permutation_results, bg=C["surface2"], padx=14, pady=12)
        summary.pack(fill="x")
        self.label(
            summary, f"Reversal distance (algorithm steps): {total}",
            10, C["text"], True
        ).pack(anchor="w")
        self.label(
            summary, "Final sorted permutation: " + "  |  ".join(map(str, final_state)),
            9, C["mint"], True
        ).pack(anchor="w", pady=(7, 0))
        if total:
            operations = "   •   ".join(
                f"{i}: reverse({bounds[0]}, {bounds[1]})"
                for i, (bounds, _state) in enumerate(self.permutation_operations, 1)
            )
        else:
            operations = "The input permutation is already sorted."
        self.label(
            self.permutation_results, operations, 8, C["muted"]
        ).pack(anchor="w", pady=(10, 0))

    def previous_permutation_step(self):
        if self.permutation_step_index > 0:
            self.permutation_step_index -= 1
            self.render_permutation_step()

    def next_permutation_step(self):
        if self.permutation_step_index < len(self.permutation_operations):
            self.permutation_step_index += 1
            self.render_permutation_step()

    def build_restriction_map_workspace(self, workspace):
        """Build the interactive restriction map using the existing lab functions."""
        controls = tk.Frame(workspace, bg=C["surface"])
        controls.pack(fill="x", padx=18, pady=(0, 12))

        self.label(controls, "DNA SEQUENCE", 8, C["muted"], True).grid(
            row=0, column=0, sticky="w", padx=(0, 8), pady=(0, 5)
        )
        self.label(controls, "RECOGNITION SITE", 8, C["muted"], True).grid(
            row=0, column=1, sticky="w", padx=(0, 8), pady=(0, 5)
        )
        self.label(controls, "CUT OFFSET", 8, C["muted"], True).grid(
            row=0, column=2, sticky="w", pady=(0, 5)
        )

        choices = [f"{i}: {name}" for i, (name, _) in enumerate(self.fasta_records)]
        if not choices:
            choices = ["No FASTA loaded"]
        self.restriction_sequence_var = tk.StringVar(value=choices[0])
        self.restriction_site_var = tk.StringVar(value="GAATTC")
        self.restriction_offset_var = tk.StringVar(value="1")

        sequence_menu = tk.OptionMenu(
            controls, self.restriction_sequence_var, *choices,
            command=lambda _value: self.update_restriction_map()
        )
        sequence_menu.config(
            bg=C["surface2"], fg=C["text"], activebackground=C["surface3"],
            activeforeground=C["text"], relief="flat", highlightthickness=0,
            font=(FONT, 9), width=22
        )
        sequence_menu["menu"].config(
            bg=C["surface2"], fg=C["text"], activebackground=C["mint"],
            activeforeground=C["bg"], font=(FONT, 9)
        )
        sequence_menu.grid(row=1, column=0, sticky="ew", padx=(0, 12))

        site_entry = tk.Entry(
            controls, textvariable=self.restriction_site_var,
            bg="#0D1920", fg=C["text"], insertbackground=C["text"],
            relief="flat", font=(FONT, 10), width=16
        )
        site_entry.grid(row=1, column=1, sticky="ew", padx=(0, 12), ipady=7)

        offset_spin = tk.Spinbox(
            controls, from_=0, to=1000000,
            textvariable=self.restriction_offset_var,
            bg="#0D1920", fg=C["text"], insertbackground=C["text"],
            buttonbackground=C["surface2"], relief="flat", width=7,
            font=(FONT, 10)
        )
        offset_spin.grid(row=1, column=2, sticky="w", ipady=5)

        self.make_button(
            controls, "Generate Map", self.update_restriction_map,
            primary=True, small=True
        ).grid(row=1, column=3, padx=(14, 0), sticky="e")

        controls.columnconfigure(0, weight=2)
        controls.columnconfigure(1, weight=1)

        self.restriction_status = self.label(
            workspace, "", 8, C["muted"]
        )
        self.restriction_status.pack(anchor="w", padx=19, pady=(0, 8))

        self.restriction_canvas = tk.Canvas(
            workspace, height=330, bg="#0D1920",
            highlightthickness=1, highlightbackground=C["border"]
        )
        self.restriction_canvas.pack(fill="x", padx=17, pady=(0, 12))
        self.restriction_canvas.bind(
            "<Configure>", lambda _event: self.update_restriction_map()
        )

        self.restriction_results = tk.Frame(workspace, bg=C["surface"])
        self.restriction_results.pack(fill="x", padx=18, pady=(0, 17))

        self.update_restriction_map()

    def update_restriction_map(self):
        if not hasattr(self, "restriction_canvas"):
            return

        canvas = self.restriction_canvas
        if not self.fasta_records:
            canvas.delete("all")
            canvas.create_text(
                max(canvas.winfo_width(), 500) / 2, 120,
                text="Load a FASTA file to generate a restriction map.",
                fill=C["muted"], font=(FONT, 10)
            )
            self.restriction_status.config(text="No DNA sequence loaded.", fg=C["gold"])
            return

        try:
            selected = self.restriction_sequence_var.get()
            record_index = int(selected.split(":", 1)[0])
            name, sequence = self.fasta_records[record_index]
            site = self.restriction_site_var.get().strip().upper()
            offset = int(self.restriction_offset_var.get())
            if not site:
                raise ValueError("Recognition site cannot be empty.")
            if any(base not in "ACGT" for base in site):
                raise ValueError("Recognition site must contain only A, C, G, and T.")
            if offset < 0 or offset > len(site):
                raise ValueError("Cut offset must be between 0 and the recognition-site length.")

            positions = find_sites(sequence, site)
            fragments = digest(sequence, site, offset)
        except (ValueError, IndexError) as error:
            canvas.delete("all")
            self.restriction_status.config(text=str(error), fg=C["gold"])
            for widget in self.restriction_results.winfo_children():
                widget.destroy()
            return

        self.restriction_status.config(
            text=f"{name}  •  {len(sequence):,} bp  •  {len(positions)} recognition site(s)",
            fg=C["mint"]
        )
        self.draw_restriction_map(canvas, sequence, site, offset, positions)
        self.render_digest_results(self.restriction_results, fragments, positions, offset)

    def draw_restriction_map(self, canvas, sequence, site, offset, positions):
        """Draw a proportional map with cut labels expressed as boundaries."""
        canvas.delete("all")
        width = max(canvas.winfo_width(), 560)
        height = max(canvas.winfo_height(), 300)
        left, right = 62, width - 38
        seq_len = len(sequence)
        if seq_len == 0:
            canvas.create_text(
                width / 2, height / 2,
                text="The selected sequence is empty.",
                fill=C["gold"], font=(FONT, 10, "bold")
            )
            return

        usable = max(1, right - left)
        axis_y = 142
        x_at = lambda boundary: left + (boundary / seq_len) * usable

        # Title and coordinate explanation
        canvas.create_text(
            left, 27, anchor="w",
            text=f"RESTRICTION MAP  /  {site}",
            fill=C["text"], font=(FONT, 11, "bold")
        )
        canvas.create_text(
            right, 27, anchor="e", text=f"{seq_len:,} bp",
            fill=C["blue"], font=(FONT, 9, "bold")
        )
        canvas.create_text(
            left, 52, anchor="w",
            text="Recognition sites are shaded; cut markers show the boundary between bases.",
            fill=C["muted"], font=(FONT, 8)
        )

        # DNA backbone and scale
        canvas.create_line(left, axis_y, right, axis_y,
                           fill=C["muted"], width=4, capstyle=tk.ROUND)
        tick_count = min(10, max(2, seq_len))
        for i in range(tick_count + 1):
            boundary = round(i * seq_len / tick_count)
            x = x_at(boundary)
            canvas.create_line(x, axis_y - 7, x, axis_y + 7,
                               fill=C["dim"], width=1)
            if i in (0, tick_count) or i % 2 == 0:
                canvas.create_text(
                    x, axis_y + 22, text=str(boundary),
                    fill=C["muted"], font=(FONT, 8)
                )

        # Recognition intervals, including overlapping sites
        for site_index, start in enumerate(positions, start=1):
            end = min(start + len(site), seq_len)
            x1, x2 = x_at(start), x_at(end)
            canvas.create_rectangle(
                x1, axis_y - 13, max(x2, x1 + 3), axis_y + 13,
                fill=C["blue_dark"], outline=C["blue"], width=1.5
            )
            canvas.create_text(
                (x1 + x2) / 2, axis_y - 27,
                text=f"Site {site_index}",
                fill=C["blue"], font=(FONT, 8, "bold")
            )

        # Cut is a boundary after `cut` bases, not a base numbered cut+1.
        cut_boundaries = [start + offset for start in positions]
        for index, cut in enumerate(cut_boundaries, start=1):
            x = x_at(cut)
            canvas.create_line(
                x, axis_y - 48, x, axis_y + 48,
                fill=C["mint"], width=2.5
            )
            label_y = 76 if index % 2 else 99
            canvas.create_line(
                x, axis_y - 49, x, label_y + 9,
                fill=C["mint_dark"], dash=(3, 3), width=1
            )
            if cut == 0:
                label = f"Cut {index}: before bp 1"
            elif cut == seq_len:
                label = f"Cut {index}: after bp {seq_len}"
            else:
                label = f"Cut {index}: after bp {cut}"
            canvas.create_text(
                x, label_y, text=label,
                fill=C["mint"], font=(FONT, 8, "bold")
            )

        if not positions:
            canvas.create_text(
                (left + right) / 2, 82,
                text="No recognition sites found",
                fill=C["gold"], font=(FONT, 10, "bold")
            )

        # Proportional digest fragments
        fragment_y1, fragment_y2 = 224, 258
        canvas.create_text(
            left, 194, anchor="w", text="DIGEST FRAGMENTS  /  PROPORTIONAL LENGTH",
            fill=C["muted"], font=(FONT, 8, "bold")
        )
        fragments = digest(sequence, site, offset)
        fragment_colors = [C["blue_dark"], C["mint_dark"], C["surface3"], C["pink"]]
        cursor = 0
        for i, fragment in enumerate(fragments):
            frag_len = len(fragment)
            x1, x2 = x_at(cursor), x_at(cursor + frag_len)
            color = fragment_colors[i % len(fragment_colors)]
            canvas.create_rectangle(
                x1, fragment_y1, max(x2, x1 + 1), fragment_y2,
                fill=color, outline=C["text"], width=1
            )
            if frag_len / seq_len >= 0.07:
                canvas.create_text(
                    (x1 + x2) / 2, (fragment_y1 + fragment_y2) / 2,
                    text=f"{frag_len} bp", fill=C["text"],
                    font=(FONT, 8, "bold")
                )
            cursor += frag_len

        # Clear legend and concise coordinate note
        legend_y = height - 28
        canvas.create_rectangle(left, legend_y - 6, left + 12, legend_y + 6,
                                fill=C["blue_dark"], outline=C["blue"])
        canvas.create_text(left + 19, legend_y, anchor="w",
                           text="Recognition site", fill=C["muted"], font=(FONT, 8))
        canvas.create_line(left + 150, legend_y - 7, left + 150, legend_y + 7,
                           fill=C["mint"], width=2)
        canvas.create_text(left + 160, legend_y, anchor="w",
                           text="Cut boundary", fill=C["muted"], font=(FONT, 8))
        canvas.create_text(
            right, legend_y, anchor="e",
            text="Coordinates count bases from the left (0 = sequence start).",
            fill=C["dim"], font=(FONT, 7)
        )

    def render_digest_results(self, parent, fragments, positions, offset):
        for widget in parent.winfo_children():
            widget.destroy()

        heading = tk.Frame(parent, bg=C["surface"])
        heading.pack(fill="x", pady=(0, 8))
        self.label(heading, "DIGEST RESULTS", 8, C["mint"], True).pack(side="left")
        self.label(
            heading, f"{len(fragments)} FRAGMENT(S)", 8, C["muted"], True
        ).pack(side="right")

        summary = tk.Frame(parent, bg=C["surface2"], padx=12, pady=11)
        summary.pack(fill="x")
        lengths = [len(fragment) for fragment in fragments]

        self.label(
            summary,
            "Fragment lengths:  " + "   |   ".join(f"{length:,} bp" for length in lengths),
            9, C["text"], True, bg=C["surface2"]
        ).pack(anchor="w")

        cuts = [start + offset for start in positions]
        if cuts:
            cut_text = "Cut boundaries: " + ", ".join(
                f"after bp {cut}" if cut > 0 else "before bp 1"
                for cut in cuts
            )
        else:
            cut_text = "No cuts were made; the sequence remains one fragment."

        self.label(
            summary, cut_text,
            8, C["mint"], True, bg=C["surface2"]
        ).pack(anchor="w", pady=(5, 0))
        self.label(
            summary,
            f"Recognition site length: {len(self.restriction_site_var.get().strip())} bp  •  Cut offset: {offset} bp",
            8, C["muted"], bg=C["surface2"]
        ).pack(anchor="w", pady=(4, 0))


    # =====================================================
    # APPLICATION ENTRY
    # =====================================================


def main():
    root = tk.Tk()
    BioKitGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()
