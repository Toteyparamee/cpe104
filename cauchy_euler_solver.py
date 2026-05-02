"""
โปรแกรมจำลองทางคณิตศาสตร์
แก้สมการเชิงอนุพันธ์ Cauchy-Euler

รูปแบบสมการ:
    a x^2 y'' + b x y' + c y = 0

วิธีแก้:
    สมมติ y = x^m  =>  สมการช่วย (auxiliary):
        a m(m-1) + b m + c = 0
    => a m^2 + (b - a) m + c = 0

ผลเฉลย:
    1) ราก m1, m2 จริงและไม่เท่ากัน:
        y = C1 x^m1 + C2 x^m2
    2) ราก m1 = m2 = m (ซ้ำ):
        y = (C1 + C2 ln x) x^m
    3) ราก เชิงซ้อน m = α ± βi:
        y = x^α [ C1 cos(β ln x) + C2 sin(β ln x) ]
"""

import tkinter as tk
from tkinter import ttk, messagebox
import cmath
import math

try:
    import matplotlib
    matplotlib.use("TkAgg")
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    HAS_MPL = True
except ImportError:
    HAS_MPL = False


def solve_cauchy_euler(a, b, c):
    """
    คำนวณรากของสมการช่วย a m^2 + (b - a) m + c = 0
    คืนค่า dict ที่มีรายละเอียดผลเฉลย
    """
    if a == 0:
        raise ValueError("ค่าสัมประสิทธิ์ a ต้องไม่เท่ากับ 0")

    A = a
    B = b - a
    C = c
    disc = B * B - 4 * A * C

    result = {
        "A": A, "B": B, "C": C,
        "discriminant": disc,
    }

    if disc > 0:
        m1 = (-B + math.sqrt(disc)) / (2 * A)
        m2 = (-B - math.sqrt(disc)) / (2 * A)
        result["case"] = "real_distinct"
        result["m1"] = m1
        result["m2"] = m2
        result["solution"] = f"y(x) = C₁·x^({m1:.4f}) + C₂·x^({m2:.4f})"
    elif disc == 0:
        m = -B / (2 * A)
        result["case"] = "real_repeated"
        result["m"] = m
        result["solution"] = f"y(x) = (C₁ + C₂·ln(x))·x^({m:.4f})"
    else:
        sqrt_disc = cmath.sqrt(disc)
        m1 = (-B + sqrt_disc) / (2 * A)
        alpha = m1.real
        beta = abs(m1.imag)
        result["case"] = "complex"
        result["alpha"] = alpha
        result["beta"] = beta
        result["solution"] = (
            f"y(x) = x^({alpha:.4f})·[C₁·cos({beta:.4f}·ln(x)) "
            f"+ C₂·sin({beta:.4f}·ln(x))]"
        )

    return result


def particular_solution(res, c1, c2):
    """สร้างฟังก์ชัน y(x) จากค่า C1, C2 ที่ผู้ใช้กำหนด"""
    case = res["case"]
    if case == "real_distinct":
        m1, m2 = res["m1"], res["m2"]
        return lambda x: c1 * (x ** m1) + c2 * (x ** m2)
    if case == "real_repeated":
        m = res["m"]
        return lambda x: (c1 + c2 * math.log(x)) * (x ** m)
    alpha, beta = res["alpha"], res["beta"]
    return lambda x: (x ** alpha) * (
        c1 * math.cos(beta * math.log(x)) + c2 * math.sin(beta * math.log(x))
    )


class CauchyEulerApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Cauchy-Euler Equation Solver")
        self.root.geometry("900x700")

        self._build_ui()

    def _build_ui(self):
        title = ttk.Label(
            self.root,
            text="โปรแกรมแก้สมการเชิงอนุพันธ์ Cauchy-Euler",
            font=("Helvetica", 16, "bold"),
        )
        title.pack(pady=10)

        eq_label = ttk.Label(
            self.root,
            text="รูปแบบสมการ:   a·x²·y″ + b·x·y′ + c·y = 0",
            font=("Helvetica", 12),
        )
        eq_label.pack(pady=2)

        # ── input frame ────────────────────────────────────────────
        input_frame = ttk.LabelFrame(self.root, text="ค่าสัมประสิทธิ์")
        input_frame.pack(padx=10, pady=10, fill="x")

        self.entry_a = self._add_entry(input_frame, "a =", 0, "1")
        self.entry_b = self._add_entry(input_frame, "b =", 1, "1")
        self.entry_c = self._add_entry(input_frame, "c =", 2, "-1")

        # ── constants frame ───────────────────────────────────────
        const_frame = ttk.LabelFrame(
            self.root, text="ค่าคงที่สำหรับวาดกราฟ (เลือกได้)"
        )
        const_frame.pack(padx=10, pady=5, fill="x")

        self.entry_c1 = self._add_entry(const_frame, "C₁ =", 0, "1")
        self.entry_c2 = self._add_entry(const_frame, "C₂ =", 1, "1")
        self.entry_xmin = self._add_entry(const_frame, "x เริ่ม =", 2, "0.1")
        self.entry_xmax = self._add_entry(const_frame, "x จบ =", 3, "5")

        # ── buttons ───────────────────────────────────────────────
        btn_frame = ttk.Frame(self.root)
        btn_frame.pack(pady=10)

        ttk.Button(btn_frame, text="คำนวณ", command=self.on_solve).grid(
            row=0, column=0, padx=5
        )
        ttk.Button(btn_frame, text="ล้างค่า", command=self.on_clear).grid(
            row=0, column=1, padx=5
        )

        # ── output frame ──────────────────────────────────────────
        out_frame = ttk.LabelFrame(self.root, text="ผลลัพธ์")
        out_frame.pack(padx=10, pady=5, fill="both", expand=False)

        self.output = tk.Text(out_frame, height=10, wrap="word",
                              font=("Courier", 11))
        self.output.pack(padx=5, pady=5, fill="both", expand=True)

        # ── plot frame ────────────────────────────────────────────
        if HAS_MPL:
            self.plot_frame = ttk.LabelFrame(self.root, text="กราฟผลเฉลย")
            self.plot_frame.pack(padx=10, pady=5, fill="both", expand=True)
            self.fig = Figure(figsize=(6, 3), dpi=100)
            self.ax = self.fig.add_subplot(111)
            self.canvas = FigureCanvasTkAgg(self.fig, master=self.plot_frame)
            self.canvas.get_tk_widget().pack(fill="both", expand=True)
        else:
            ttk.Label(
                self.root,
                text="(ไม่พบ matplotlib — ส่วนกราฟถูกปิดใช้งาน)",
                foreground="red",
            ).pack(pady=5)

    def _add_entry(self, parent, label, col, default=""):
        ttk.Label(parent, text=label).grid(row=0, column=col * 2,
                                           padx=5, pady=5, sticky="e")
        entry = ttk.Entry(parent, width=10)
        entry.grid(row=0, column=col * 2 + 1, padx=5, pady=5)
        entry.insert(0, default)
        return entry

    # ── event handlers ───────────────────────────────────────────
    def on_solve(self):
        try:
            a = float(self.entry_a.get())
            b = float(self.entry_b.get())
            c = float(self.entry_c.get())
        except ValueError:
            messagebox.showerror("Error", "กรุณาใส่ค่า a, b, c เป็นตัวเลข")
            return

        try:
            res = solve_cauchy_euler(a, b, c)
        except ValueError as e:
            messagebox.showerror("Error", str(e))
            return

        self._show_result(a, b, c, res)
        if HAS_MPL:
            self._draw_plot(res)

    def _show_result(self, a, b, c, res):
        self.output.delete("1.0", tk.END)
        lines = []
        lines.append(f"สมการต้นฉบับ:  {a}·x²·y″ + {b}·x·y′ + {c}·y = 0")
        lines.append("")
        lines.append("ขั้นที่ 1) สมมติ  y = x^m")
        lines.append("ขั้นที่ 2) แทนใน Cauchy-Euler => สมการช่วย:")
        lines.append(
            f"          {res['A']}·m² + ({res['B']})·m + ({res['C']}) = 0"
        )
        lines.append(f"          discriminant Δ = {res['discriminant']:.4f}")
        lines.append("")

        if res["case"] == "real_distinct":
            lines.append("ผลของรากสมการ: ราก จริง และไม่ซ้ำกัน")
            lines.append(f"   m₁ = {res['m1']:.6f}")
            lines.append(f"   m₂ = {res['m2']:.6f}")
        elif res["case"] == "real_repeated":
            lines.append("ผลของรากสมการ: ราก จริง และซ้ำกัน")
            lines.append(f"   m = {res['m']:.6f}")
        else:
            lines.append("ผลของรากสมการ: รากเชิงซ้อน  m = α ± βi")
            lines.append(f"   α = {res['alpha']:.6f}")
            lines.append(f"   β = {res['beta']:.6f}")

        lines.append("")
        lines.append("ผลเฉลยทั่วไป (general solution):")
        lines.append(f"   {res['solution']}")
        self.output.insert(tk.END, "\n".join(lines))

    def _draw_plot(self, res):
        try:
            c1 = float(self.entry_c1.get())
            c2 = float(self.entry_c2.get())
            xmin = float(self.entry_xmin.get())
            xmax = float(self.entry_xmax.get())
        except ValueError:
            return

        if xmin <= 0:
            xmin = 0.01
        if xmax <= xmin:
            xmax = xmin + 1

        f = particular_solution(res, c1, c2)
        n = 400
        step = (xmax - xmin) / (n - 1)
        xs = [xmin + i * step for i in range(n)]
        ys = []
        for x in xs:
            try:
                ys.append(f(x))
            except (ValueError, ZeroDivisionError, OverflowError):
                ys.append(float("nan"))

        self.ax.clear()
        self.ax.plot(xs, ys, color="steelblue", linewidth=2)
        self.ax.axhline(0, color="gray", linewidth=0.5)
        self.ax.set_title("ผลเฉลยเฉพาะ y(x) ตามค่า C₁, C₂ ที่กำหนด")
        self.ax.set_xlabel("x")
        self.ax.set_ylabel("y(x)")
        self.ax.grid(True, alpha=0.3)
        self.canvas.draw()

    def on_clear(self):
        for e in (self.entry_a, self.entry_b, self.entry_c,
                  self.entry_c1, self.entry_c2,
                  self.entry_xmin, self.entry_xmax):
            e.delete(0, tk.END)
        self.output.delete("1.0", tk.END)
        if HAS_MPL:
            self.ax.clear()
            self.canvas.draw()


def main():
    root = tk.Tk()
    CauchyEulerApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
