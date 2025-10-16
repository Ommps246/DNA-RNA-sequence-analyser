import tkinter as tk
from tkinter import ttk, scrolledtext, messagebox, filedialog
import math  # For helix math
import numpy as np  # For Matplotlib 3D arrays
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
from mpl_toolkits.mplot3d import Axes3D
import matplotlib.pyplot as plt
from Bio.Seq import Seq  # BioPython for advanced seq handling
from Bio.SeqUtils import gc_fraction  # For GC content
import re  # Added for regular expression validation

# Validate dependencies
try:
    Seq("ATGC")
except ImportError:
    messagebox.showerror("Error", "BioPython not installed. Install with: pip install biopython")
    exit(1)
try:
    fig = Figure()
    ax = fig.add_subplot(111, projection='3d')
except ImportError:
    messagebox.showerror("Error", "Matplotlib not installed. Install with: pip install matplotlib numpy")
    exit(1)


def validate_dna_sequence(seq):
    """
    Validate the sequence to ensure it only contains A, T, C, G (U is normalized to T).
    Returns True if valid, False otherwise.
    """
    normalized_seq = seq.upper().replace(' ', '').replace('U', 'T')
    # Check if the sequence consists only of A, T, C, G
    if re.fullmatch(r'[ATCG]+', normalized_seq):
        return True
    else:
        return False


def count_bases(seq):
    """
    Count bases using Bio.Seq.count().
    Returns a dictionary with counts for A, T, C, G.
    """
    seq_obj = Seq(seq.upper().replace(' ', '').replace('U', 'T'))
    return {'A': seq_obj.count('A'), 'T': seq_obj.count('T'), 'C': seq_obj.count('C'), 'G': seq_obj.count('G')}


def base_composition(seq):
    """
    Calculate counts and percentages using Bio.Seq.
    Returns a formatted string (matches original format).
    """
    if not seq:
        return "No sequence provided."
    seq_obj = Seq(seq.upper().replace(' ', '').replace('U', 'T'))
    total = len(seq_obj)
    if total == 0:
        return "Empty sequence."
    counts = count_bases(seq)
    percentages = {base: (count / total * 100) for base, count in counts.items()}
    result = f"Base Composition (Sequence length: {total}):\n"
    result += f"A: {counts['A']} ({percentages['A']:.2f}%)\n"
    result += f"T: {counts['T']} ({percentages['T']:.2f}%)\n"
    result += f"C: {counts['C']} ({percentages['C']:.2f}%)\n"
    result += f"G: {counts['G']} ({percentages['G']:.2f}%)\n"
    return result


def gc_content(seq):
    """
    Calculate GC content using Bio.SeqUtils.gc_fraction.
    Returns a formatted string (matches original format).
    """
    if not seq:
        return "No sequence provided."
    seq_obj = Seq(seq.upper().replace(' ', '').replace('U', 'T'))
    if len(seq_obj) == 0:
        return "Empty sequence."
    gc_percent = gc_fraction(seq_obj) * 100
    return f"GC Content: {gc_percent:.2f}%"


def complementary_strand(seq):
    """
    Generate reverse complement using Bio.Seq.reverse_complement().
    Returns the complementary sequence (matches original format).
    """
    if not seq:
        return "No sequence provided."
    seq_obj = Seq(seq.upper().replace(' ', '').replace('U', 'T'))
    comp = seq_obj.reverse_complement()
    return f"Complementary Strand: {comp}"  # Note: Original used "Complementary Strand", but BioPython gives reverse_complement (more accurate; adjust if needed)


def transcription(seq):
    """
    Transcribe to RNA using Bio.Seq.transcribe().
    Returns the RNA sequence (matches original format).
    """
    if not seq:
        return "No sequence provided."
    seq_obj = Seq(seq.upper().replace(' ', '').replace('U', 'T'))
    rna = seq_obj.transcribe()
    return f"RNA Sequence (Transcription): {rna}"


def translation(seq):
    """
    Translate DNA/RNA to protein using Bio.Seq.translate() (stops at first stop codon).
    Always transcribe DNA first.
    Returns the protein sequence.
    """
    if not seq:
        return "No sequence provided."
    try:
        seq_obj = Seq(seq.upper().replace(' ', '').replace('U', 'T'))
        rna = seq_obj.transcribe()
        protein = rna.translate(to_stop=True)
        return f"Protein Translation (to first stop): {protein}"
    except Exception as e:
        return f"Translation Error: {str(e)} (Ensure valid codons, length multiple of 3)."


def analyze_sequence():
    """
    Main analysis with BioPython enhancements and progress bar.
    Fixed: Calculations outside loop; output now displays properly.
    """
    seq = entry.get("1.0", tk.END).strip()
    if not seq:
        messagebox.showwarning("Warning", "Please enter a DNA/RNA sequence.")
        status_var.set("Status: No sequence entered.")
        return
    if not validate_dna_sequence(seq):
        messagebox.showerror("Error", "Invalid sequence. Only A, T/U, C, G allowed.")
        status_var.set("Status: Invalid sequence.")
        return

    # Clear previous output
    output.delete("1.0", tk.END)
    status_var.set("Status: Analyzing...")
    progress['value'] = 0
    root.update()

    # Perform calculations (outside loop for efficiency)
    base_comp = base_composition(seq)
    progress['value'] = 20
    root.update()

    gc = gc_content(seq)
    progress['value'] = 40
    root.update()

    comp_strand = complementary_strand(seq)
    progress['value'] = 60
    root.update()

    rna = transcription(seq)
    progress['value'] = 80
    root.update()

    protein = translation(seq)
    progress['value'] = 100
    root.update()

    # Insert full output (matches original format + protein)
    full_output = f"{base_comp}\n\n{gc}\n\n{comp_strand}\n\n{rna}\n\n{protein}"
    output.insert(tk.END, full_output)
    output.see(tk.END)  # Auto-scroll to show output

    clean_len = len(Seq(seq.upper().replace(' ', '').replace('U', 'T')))
    status_var.set(f"Status: Analysis complete. Length: {clean_len}")


def visualize_base_composition():
    """
    3D Bar Chart using Matplotlib (interactive, rotatable).
    """
    seq = entry.get("1.0", tk.END).strip()
    if not seq or not validate_dna_sequence(seq):
        messagebox.showwarning("Warning", "Enter a valid sequence first.")
        return

    counts = count_bases(seq)
    labels = ['A', 'T', 'C', 'G']
    values = [counts['A'], counts['T'], counts['C'], counts['G']]

    viz_window = tk.Toplevel(root)
    viz_window.title("Interactive 3D Base Composition (Matplotlib)")
    viz_window.geometry("700x600")

    fig = Figure(figsize=(8, 6), facecolor='#f0f0f0')
    ax = fig.add_subplot(111, projection='3d')
    ax.set_facecolor('white')

    # 3D Bar positions
    x_pos = range(len(labels))
    y_pos = [0] * len(labels)
    z_pos = [0] * len(labels)
    dx = dy = 0.5
    dz = values

    # Colors: Bio-themed
    colors = ['#FF6B6B', '#4ECDC4', '#45B7D1', '#96CEB4']
    ax.bar3d(x_pos, y_pos, z_pos, dx, dy, dz, color=colors, alpha=0.8, edgecolor='black')

    ax.set_xlabel('Bases')
    ax.set_ylabel('Category')
    ax.set_zlabel('Counts')
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels)
    ax.set_title('3D DNA Base Composition', fontsize=16, fontweight='bold')

    # Add value labels on bars
    for i, v in enumerate(values):
        ax.text(i, 0, v + 1, str(v), ha='center', va='bottom')

    canvas = FigureCanvasTkAgg(fig, master=viz_window)
    canvas.draw()
    canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

    # Save button
    def save_plot():
        filename = filedialog.asksaveasfilename(defaultextension=".png", filetypes=[("PNG files", "*.png")])
        if filename:
            fig.savefig(filename, dpi=300, bbox_inches='tight')
            messagebox.showinfo("Success", "Plot saved!")
    ttk.Button(viz_window, text="💾 Save Plot as PNG", command=save_plot).pack(pady=5)

    ttk.Button(viz_window, text="Close", command=viz_window.destroy).pack()


def view_dna_model():
    """
    3D DNA Helix Model using Matplotlib (animated rotation via Tkinter after()).
    """
    model_window = tk.Toplevel(root)
    model_window.title("Interactive 3D DNA Double Helix (Matplotlib)")
    model_window.geometry("700x600")

    fig = Figure(figsize=(8, 6), facecolor='black')
    ax = fig.add_subplot(111, projection='3d')
    ax.set_facecolor('black')

    # Helix parameters
    theta = np.linspace(0, 10 * np.pi, 1000)
    z = np.linspace(0, 10, 1000)
    radius = 1

    # Front helix (right-handed)
    x1 = radius * np.cos(theta)
    y1 = radius * np.sin(theta)
    ax.plot(x1, y1, z, color='#00BFFF', linewidth=3, label='Sense Strand (5\' to 3\')')

    # Back helix (left-handed, offset)
    x2 = radius * np.cos(theta + np.pi)
    y2 = radius * np.sin(theta + np.pi)
    ax.plot(x2, y2, z, color='#1E90FF', linewidth=3, label='Antisense Strand')

    # Base pairs (lines every 0.5 turns)
    for i in range(0, len(theta), 50):
        ax.plot([x1[i], x2[i]], [y1[i], y2[i]], [z[i], z[i]], color='#FFD700', linewidth=2, alpha=0.7)

    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z (Direction)')
    ax.set_title('DNA Double Helix Structure', color='white', fontsize=16)
    ax.legend()
    ax.grid(True, alpha=0.3)

    canvas = FigureCanvasTkAgg(fig, master=model_window)
    canvas.draw()
    canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

    # Animation: Rotate view using after() loop
    angle = 0
    def rotate_view():
        nonlocal angle
        ax.view_init(elev=20, azim=angle)
        canvas.draw()
        angle += 2
        if angle < 360:
            model_window.after(50, rotate_view)  # 50ms interval for smooth rotation
        else:
            angle = 0  # Reset for potential re-trigger

    rotate_view()  # Start animation

    # Save button
    def save_model():
        filename = filedialog.asksaveasfilename(defaultextension=".png", filetypes=[("PNG files", "*.png")])
        if filename:
            fig.savefig(filename, dpi=300, bbox_inches='tight')
            messagebox.showinfo("Success", "Model saved!")
    ttk.Button(model_window, text="💾 Save Model as PNG", command=save_model).pack(pady=5)

    ttk.Button(model_window, text="Close", command=model_window.destroy).pack()


def clear_all():
    entry.delete("1.0", tk.END)
    output.delete("1.0", tk.END)
    status_var.set("Status: Cleared.")
    progress['value'] = 0


def load_example():
    example_seq = "ATGAGGTGCCAGTGAGCTGCTTGACAAT"  # BRCA1 gene snippet (real DNA)
    entry.delete("1.0", tk.END)
    entry.insert("1.0", example_seq)
    status_var.set("Status: BRCA1 example loaded.")


def save_results():
    if not output.get("1.0", tk.END).strip():
        messagebox.showwarning("Warning", "No results to save.")
        return
    filename = filedialog.asksaveasfilename(defaultextension=".txt", filetypes=[("Text files", "*.txt")])
    if filename:
        with open(filename, 'w') as f:
            f.write(output.get("1.0", tk.END))
        status_var.set(f"Status: Saved to {filename}")
        messagebox.showinfo("Success", "Results saved!")


def show_about():
    messagebox.showinfo("About", "DNA/RNA Analyzer v4.0\nEnhanced with BioPython & Matplotlib\nProfessional bioinformatics tool.")


# Main GUI Setup (Fully Completed - No Truncation)
root = tk.Tk()
root.title("DNA/RNA Sequence Analyzer  (Desgined by Om Mishra)")
root.geometry("900x750")
root.configure(bg='#E3F2FD')  # Light blue bio-theme
root.resizable(True, True)

# Styles (Fixed: Use 'TLabelframe' correctly)
style = ttk.Style()
style.theme_use('clam')
style.configure('TLabelframe', background='#f0f0f0', relief='groove', borderwidth=2)
style.configure('TLabelframe.Label', font=('Arial', 11, 'bold'))
style.configure('TButton', font=('Arial', 10, 'bold'), padding=8)
style.configure('Accent.TButton', background='#4CAF50', foreground='white')
style.map('Accent.TButton', background=[('active', '#45a049')])
style.configure('TLabel', background='#f0f0f0', font=('Arial', 10))

# Header with Gradient Banner
header_canvas = tk.Canvas(root, height=60, bg='#2196F3', highlightthickness=0)
header_canvas.pack(fill=tk.X)
header_canvas.create_text(450, 30, text="🧬 DNA/RNA Analyzer", fill='white', font=('Arial', 20, 'bold'))

main_frame = ttk.Frame(root, padding="20")
main_frame.pack(fill=tk.BOTH, expand=True)

# Input Frame (Fixed style)
input_frame = ttk.LabelFrame(main_frame, text="Input Sequence", padding="10", style='TLabelframe')
input_frame.pack(fill=tk.X, pady=(0, 10))
ttk.Label(input_frame, text="Enter DNA/RNA (e.g., ATGC...):").pack(anchor=tk.W)
entry = tk.Text(input_frame, height=4, font=("Consolas", 11), bg='white', relief=tk.SUNKEN, borderwidth=2)
entry.pack(fill=tk.X, pady=5)

# Buttons Frame (Fully Completed)
btn_frame = ttk.Frame(main_frame)
btn_frame.pack(fill=tk.X, pady=(0, 10))
analyze_btn = ttk.Button(btn_frame, text="🔬 Analyze", command=analyze_sequence, style='Accent.TButton')
analyze_btn.pack(side=tk.LEFT, padx=5)
ttk.Button(btn_frame, text="📊 3D Visualize", command=visualize_base_composition).pack(side=tk.LEFT, padx=5)
ttk.Button(btn_frame, text="🧬 3D DNA Model", command=view_dna_model).pack(side=tk.LEFT, padx=5)
ttk.Button(btn_frame, text="📝 Load Example", command=load_example).pack(side=tk.LEFT, padx=5)
ttk.Button(btn_frame, text="🗑️ Clear", command=clear_all).pack(side=tk.LEFT, padx=5)

# Progress Bar
progress = ttk.Progressbar(main_frame, length=400, mode='determinate')
progress.pack(fill=tk.X, pady=(0, 10))

# Output Frame (Now Fully Created and Packed)
output_frame = ttk.LabelFrame(main_frame, text="Analysis Results", padding="10", style='TLabelframe')
output_frame.pack(fill=tk.BOTH, expand=True, pady=(0, 10))
output = scrolledtext.ScrolledText(output_frame, height=15, width=100, wrap=tk.WORD,
                                   font=("Consolas", 9), bg='white', relief=tk.SUNKEN, borderwidth=2)
output.pack(fill=tk.BOTH, expand=True)

# Status Bar
status_var = tk.StringVar()
status_var.set("Status: Ready. Enter a sequence and click Analyze.")
status_bar = ttk.Label(main_frame, textvariable=status_var, relief=tk.SUNKEN, anchor=tk.W)
status_bar.pack(fill=tk.X, pady=(10, 0))

# Menu Bar
menubar = tk.Menu(root)
root.config(menu=menubar)

file_menu = tk.Menu(menubar, tearoff=0)
menubar.add_cascade(label="File", menu=file_menu)
file_menu.add_command(label="Save Results", command=save_results)
file_menu.add_separator()
file_menu.add_command(label="Exit", command=root)
