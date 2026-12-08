# Plot

**Plot** is a simple tool for making multi-panel scientific figures for research papers.
It runs in your web browser. You do not need to install anything.

The controls are on the left. Your figure is drawn on the right and updates as you change things. The left side has five sections, from top to bottom:

| Section | What you do there |
|---|---|
| **1 · Layout and figure size** | Choose how many graphs (rows × columns) and the size of the figure. |
| **2 · Data files** | Load your data files. |
| **3 · Panels** | Choose a graph and set its curves, axis labels, ranges and legend. |
| **4 · Global style** | Font, ticks, frame and panel letters for all graphs. |
| **5 · Export and session** | Save the figure as an image or PDF, and save your work as a session. |

---

## Contents

1. [What Plot can do](#1-what-plot-can-do)
2. [How to open Plot](#2-how-to-open-plot)
3. [Quick start](#3-quick-start)
4. [Step 1: Layout and figure size](#4-step-1-layout-and-figure-size)
5. [Step 2: Load your data files](#5-step-2-load-your-data-files)
6. [Step 3: Set up each graph](#6-step-3-set-up-each-graph)
7. [Step 4: Global style](#7-step-4-global-style)
8. [Step 5: Export the figure](#8-step-5-export-the-figure)
9. [Step 6: Save and load your work (sessions)](#9-step-6-save-and-load-your-work-sessions)
10. [Writing labels with LaTeX](#10-writing-labels-with-latex)
11. [Tips, limits and problems](#11-tips-limits-and-problems)

---

## 1. What Plot can do

- Arrange up to **26 graphs** in rows and columns (for example 2x4 or 3x3).
- Label each graph automatically: **(a), (b), (c) … (z)**.
- Read data from `.dat`, `.txt`, `.csv`, `.tsv`, `.xy` and `.out` files.
- Plot any column against any other column, with **error bars** if you want them.
- Put **several curves** in one graph, each with its own legend name.
- Add **reference lines** (vertical or horizontal) at any x or y position, with their own line type, colour and label.
- Add a **text label** to any curve, at a corner or any position inside the graph.
- **Zoom** into any region, read the **cursor position**, **measure** Δx and Δy between two points, and **undo/redo** any change.
- Change the **line type, point type, line width, point size and colour** of each curve.
- Write axis labels in plain text or **LaTeX**, with **bold** and *italic* options.
- Place each graph's **legend** exactly, with x and y values from 0 to 1.
- Choose the **font** (for example Times New Roman) and the number of **major and minor ticks**.
- **Export** as PNG, JPEG, PDF or SVG at any resolution.
- **Save** your work as a session file in a folder you choose, and open it again later.

---

## 2. How to open Plot

| Version | How to open | Needs internet? |
|---|---|---|
| **Website** | Open **https://etherplot.github.io** | Yes |
| **Offline file** `Plot.html` | Double-click it. It opens in your web browser. | No |
| **Online file** `Plot_online.html` | Double-click it. Same as the website, but from your own copy. | Yes |

All three have the same features. `Plot_online.html` and the website load their plotting tools from the internet (your browser keeps them after the first time). `Plot.html` has everything inside, so it also works without internet, but it is larger (about 2.8 MB instead of 55 KB). **Chrome or Edge** is recommended, because there you can choose the folder when you save a session (see section 9).

> The first time you open Plot, it shows **sample data** so you can see how everything works.
> When you load your own files, you can remove the sample files with the **Remove** button.

---

## 3. Quick start

1. **Layout:** type the grid, for example `2x3`, and press **Enter**.
2. **Data:** click **Choose Files** and select your data files.
3. **Graphs:** click a graph button, for example **(a)**. Choose the file and the X and Y columns.
4. **Style:** type your axis labels. Change the font, ticks and line style if you want.
5. **Export:** choose the format and resolution, then click **Export figure**.
6. **Save:** click **Save session** (top of the left panel), choose a folder, type a file name and click **Save**.

The sections below explain each step in more detail.

---

## 4. Step 1: Layout and figure size

| Setting | What it does |
|---|---|
| **Grid (rows×cols)** | Type rows and columns, for example `2x4` (2 rows, 4 columns = 8 graphs). Press **Enter**. |
| **Width / Height (cm)** | The real size of the whole figure in centimetres. |
| **Preset** | Common journal sizes: single column 8.6 cm, double column 17.8 cm, Nature 18.3 cm and others. |
| **Rows / Columns** | The same as Grid, with separate number boxes. |
| **Horizontal / Vertical gap** | Space between the graphs. A bigger number gives more space. |
| **Hide inner labels** | Shows axis labels only on the bottom row and the left column. Good when graphs share the same axes. |
| **Margin L, R, T, B** | Empty space around the whole figure (left, right, top, bottom), in pixels. Increase **L** if a Y label is cut off. |

> **Why cm?** Plot uses real sizes. A 17.8 cm wide figure with 9 pt text prints at exactly that size in your paper.

---

## 5. Step 2: Load your data files

Load your files in one of two ways:

- Click **Choose Files** and select one or more files, **or**
- Drag the files from your computer and drop them in the dashed box below the button.

Each loaded file is listed with its number of rows and columns and its column names. A red **#number** appears next to files that have the **same name** (see below).

**What kind of files work?**

- Columns separated by **spaces, tabs, commas or semicolons**.
- Lines starting with `#`, `%` or `!` are **comments** and are skipped.
- If the first line has text (like `T  M  dM`), it is used as the **column names**.
- Fortran numbers like `1.0D-3` are read correctly.

Example file:

```
# T(K)   M(emu/g)   dM
2        2.40       0.03
9        2.39       0.04
16       2.37       0.03
```

### Files with the same name: #numbers

If you load two or more files with the **same name** (for example `DOS.dat` from different folders), Plot numbers them **#1, #2, #3 …** in the order you loaded them.

- The number appears in red next to the file name.
- The same number appears when you choose a file for a curve (`DOS.dat #2`).
- Each file keeps its number. If you remove #2, the others stay #1 and #3.

> **Tip:** The browser does not tell Plot which folder a file came from. Load files in a fixed order and write down which number belongs to which folder.

---

## 6. Step 3: Set up each graph

### 6.1 Choose a graph

In section **3 · Panels** there is one button for each graph, (a), (b), (c) …, arranged like your figure. The **red** button is the graph you are editing now. Click another button to edit that graph.

**To swap two graphs,** drag one button onto another. For example, dragging **(a)** onto **(d)** puts the graph from (a) into position (d) and the graph from (d) into position (a). Everything moves with the graph: curves, labels, axis ranges, legend, text labels and reference lines. The letters stay with the positions, so the top-left graph is always (a). The button under the pointer is outlined while you drag.

Without dragging (touchpad, touch screen or keyboard): select a graph, then choose a graph in **Swap with…** at the top of its settings box. **Ctrl+Z** undoes a swap.

### 6.2 Axis labels, ranges and legend

| Setting | What it does |
|---|---|
| **X label** (and **Y label** below it) | Text for the axis. Plain text or LaTeX (see section 10). |
| **B** and **I** buttons | Make the label **bold** or *italic*. |
| **X min, X max, Y min, Y max** | The axis range. Leave empty for automatic. |
| **Legend position** | Top right, top left, bottom right, bottom left, outside right, or **Custom (x, y)**. |
| **Legend x / Legend y** | Exact legend position inside **this** graph, from 0 to 1 (see 6.3). |
| **X label pt / Y label pt** | Font size of the axis labels. |
| **X ticks pt / Y ticks pt** | Font size of the numbers on the axes. |
| **X step / Y step** | Distance between major ticks, for example `50`. Leave empty for automatic. |
| **log x / log y** | Logarithmic scale. |
| **Legend** | Shows a legend for curves that have a legend name. |
| **X offset / Y offset** | Added to every point of **every curve in this graph**: x + X offset, y + Y offset. Positive values move the curves right or up. For example, an X offset of −5.3 turns absolute energies into *E* − *E*<sub>F</sub> when *E*<sub>F</sub> = 5.3 eV. |
| **Reference lines** | Straight lines at a fixed x or y (see 6.5). |
| **Style → all** | Copies this graph's label sizes, bold/italic and legend settings (including legend x and y) to **all** graphs. Offsets and reference lines are not copied. |

### 6.3 Placing the legend exactly

Each graph has its **own** legend position. To place it exactly:

1. Select the graph with its button, for example **(c)**.
2. Type values in **Legend x** and **Legend y**. The position changes to **Custom (x, y)** automatically.

The values go from **0 to 1**, measured inside the graph's frame:

| | 0 | 0.5 | 1 |
|---|---|---|---|
| **Legend x** | left edge | middle | right edge |
| **Legend y** | bottom edge | middle | top edge |

Examples: **x = 0.05, y = 0.95** is the top-left corner; **x = 0.5, y = 0.1** is the bottom centre.
The legend's nearest corner or edge is placed at that point, so it stays inside the graph.

### 6.4 Curves (series)

Each curve in a graph is called a **series**.

| Setting | What it does |
|---|---|
| **File** | Which data file to use. Same-name files show their #number. |
| **X col / Y col** | Column numbers for X and Y. The first column is 1. |
| **Y error** (and **X error**) | Column with the error values. Choose **0 · none** for no error bars. |
| **Line type / Line width (pt)** | Solid, dashed, dotted, dash-dot, long dash, long dash-dot; and the line thickness. |
| **Point type / Point size** | Circle, square, diamond, triangles, pentagon, hexagon, star, cross and more; and the size. |
| **Legend name** | The name in the legend. Leave empty for no legend entry. |
| **Draw** | Line + points, line only, or points only. |
| **hollow** | Empty (open) points instead of filled ones. |
| **Colour** | Colour of the line, points and error bars. Click the colour box to open the palette: a row of colour-blind-safe colours and a grid of standard colours. **More colours…** opens a gradient and a box for a hex code such as `#1a5fb4`. Custom colours you used recently appear in the palette too. It looks the same in every browser. |
| **X scale / Y scale** | Multiply this curve's x or y values before plotting, for example to change units. The **offset** is set for the whole graph (see 6.2). |
| **show** | Hides the curve without deleting it. |
| **Duplicate** | Makes a copy of this curve. |
| **Text label** | Optional text for this curve, shown inside the graph, e.g. `$T_N$ = 120 K` (LaTeX works). See 6.6. |
| **✕** | Deletes this curve. |

To add another curve to the same graph, click **+ Add series** below the curve boxes. **Reset panel** (next to it) clears all settings of the selected graph.

### 6.5 Reference lines (straight lines at a fixed x or y)

A reference line is a straight line across a graph, for example a vertical line at a transition temperature, or a horizontal line at zero or at the Fermi level. Each graph has its own reference lines.

1. Select the graph with its button, for example **(a)**.
2. In the graph's axes box, under **Reference lines**, click **+ Vertical** or **+ Horizontal**.
3. Set the line:

| Setting | What it does |
|---|---|
| **Direction** | **Vertical** (a line at x = position) or **Horizontal** (a line at y = position). |
| **Position** | The x value (vertical line) or y value (horizontal line), in the units of the axis. |
| **Line type** | Solid, dashed, dotted, dash-dot, long dash, long dash-dot. |
| **Width (pt)** | Thickness of the line. |
| **Colour** | Colour of the line and its label (same colour palette as for curves). |
| **Label** | Optional text next to the line, for example `$T_c$` or `$E_F$`. LaTeX works here too. A vertical line's label is at the top; a horizontal line's label is at the right end. |
| **show** | Hides the line without deleting it. |
| **behind data** | Draws the line behind the curves (ticked) or on top of them. |
| **Delete line** | Removes the line. |

You can add as many reference lines as you like. They also work on log-scale axes, and they appear in all exports.

---

### 6.6 Text labels for curves

Each curve can have its own text in the graph, for example to name curves directly instead of using a legend, or to note a transition temperature.

In the curve's box, under **Text label**:

| Setting | What it does |
|---|---|
| **Text** | The text. Plain text or LaTeX, for example `$T_N$ = 120 K`. Leave it empty for no label. |
| **Position** | Top left, top right, bottom left, bottom right, or **Custom (x, y)**. |
| **x / y** | Exact position inside this graph, from 0 to 1 (0 = left/bottom, 1 = right/top). Typing a value switches to Custom. |
| **Size (pt)** | Font size of the label. |
| **Curve colour** | Ticked: the label has the curve's colour. Untick it, or pick a **Text colour**, for any other colour. |
| **B / I** | Bold and italic. |

Labels of several curves at the same corner are stacked one below the other. A hidden curve also hides its label. If a label shares a corner with the legend, move one of them.

### 6.7 Zoom, cursor position and measuring

- **Zoom:** drag a box over the part of a graph you want to see. **Double-click** the graph to go back to the full range. A zoom fills in the graph's **X min / X max / Y min / Y max**, so you can see or fine-tune the range, and the exported figure shows the same view.
- **Cursor position:** move the pointer over a graph. The box at the bottom left of the figure area shows the graph and the pointer's **x** and **y**, for example `(c) x = −1.234 y = 0.567`. This also works on log-scale axes.
- **Measure:** click **Measure** in the top bar, then click a first point and a second point in the same graph. Plot marks both points and shows **Δx** and **Δy**, for example the width of a band gap or the distance between two peaks. A third click starts a new measurement. Press **Esc** or click **Measure** again to stop. While Measure is on, dragging does not zoom. The measuring marks are never included in exports.
- **Hover:** pointing at a data point also shows that point's exact values and the curve's name.

### 6.8 Undo and redo

- **Ctrl+Z** (Cmd+Z on a Mac) undoes the last change: a setting, a curve, a zoom or a reset. **Ctrl+Y** or **Ctrl+Shift+Z** redoes it. The **↶ Undo** and **↷ Redo** buttons in the top bar do the same.
- Plot remembers up to 200 steps.
- While the cursor is in a text box, Ctrl+Z undoes your typing in that box instead.
- **New session** and **Load session** start a fresh history, because the data files of the earlier session are no longer loaded.

## 7. Step 4: Global style

Open section **4 · Global style**. These settings apply to **all** graphs.

| Setting | What it does |
|---|---|
| **Font** | The font for the whole figure, for example Times New Roman or Arial. Choose "Custom" to type the name of any font installed on your computer. |
| **Major ticks / Minor per major** | About how many numbered ticks per axis, and how many small ticks between them (`0` = none). |
| **Direction** | Ticks inside the frame, outside, or none. |
| **Panel letters: Format / Place** | Style of the letters: (a), a), a, (A), A; and where they appear. |
| **Major len / Minor len** | Length of the big and small ticks. |
| **Tick width / Frame** | Thickness of the ticks and of the frame lines. |
| **Box frame** | Frame and ticks on all four sides. |
| **Grid lines / Minor grid** | Light grey lines behind the data. |
| **Number format** | How large or small numbers look: ×10ⁿ, 1e5, SI (k, M) or plain. |
| **Error cap** | Width of the small bars at the ends of error bars. |
| **Legend font** | Font size of the legends. |
| **Panel letters: Show / Size / Bold** | Turn letters on or off, and set their size and weight. |
| **Apply to every panel** | Set one line width and point size, or one label and tick size, for **all** curves and graphs with one click. |

---

## 8. Step 5: Export the figure

| Setting | What it does |
|---|---|
| **Format** | **PNG** (most uses), **JPEG** (smaller file), **PDF (vector)** (sharp at any zoom, good for LaTeX papers), **PDF (raster)** (PDF with a high-resolution picture), **SVG** (for editing in Inkscape or Illustrator). |
| **Resolution (dpi)** | **300** is the usual minimum for journals; **600** is very sharp. |
| **Export figure** | Saves the figure to your **Downloads** folder, using the **File name** box. |
| **Save session (.json)** | Saves all your work. Opens a Save window (see section 9). The same button is also at the top of the left panel. |

> **Note about vector PDF:** vector PDF can only use the fonts **Times, Helvetica and Courier**.
> For other fonts, choose **PNG at 600 dpi** or **PDF (raster)**.
> In vector PDF, write symbols such as arrows and Greek letters in LaTeX (`$\uparrow$`, `$\alpha$`), not as copied Unicode symbols.

---

## 9. Step 6: Save and load your work (sessions)

A **session** file stores **all settings and all loaded data**, so you can open the same figure again later and change it.

### How to save

It works like **Load session** (and like **Choose Files** for data), but in the other direction:

1. Click **Save session**. It is at the top of the left panel, below **+ New session**, and also in section **5 · Export and session**.
2. Your computer's **Save** window opens, the same kind of window as when you open a file.
3. **Go to the folder** where you want to keep the session.
4. **Type a file name**, for example `Fig3_magnetisation_U4`, and click **Save**.

The file is saved as `Fig3_magnetisation_U4.json`. If you click **Cancel**, nothing is saved.
Because Chrome and Edge write the file straight into the folder you chose, it does **not** appear in the browser's download list.
Next time you click **Save session**, the window opens in the **same folder you used last time** and suggests the last name you used.

> **The Save window needs Chrome or Edge.** It works on the website and with both files. Firefox and Safari do not have it.

### In Firefox and Safari

In **Firefox and Safari**, the browser does not allow a Save window. Plot then shows a small **Save session** box instead:

1. Type a **file name**.
2. Click **Save**, or press **Enter**.

The box shows the message "The file will be saved in the download folder set in your browser. You can also find it in the browser's download list." The file goes to the download folder set in your browser settings (usually *Downloads*), and it appears in the browser's download list, like any other download. In these browsers you cannot choose another folder from Plot.

> In Firefox you can turn on "Always ask where to save files" in the browser settings. Then Firefox also asks for a folder.

### Good to know

- The name of the current session and the time it was saved are shown in the top bar.
- Plot also remembers your last work automatically in the same browser. This is only a convenience, so use **Save session** for anything important.

### How to load

Click **Load session** at the top of the left panel (below **+ New session**) and choose a saved `.json` file. Everything comes back exactly as it was, including the #numbers.

### How to start a new, empty session

When you open Plot, it automatically shows your **last work**. This working copy is kept by your browser; it is **not** your saved session file.

To start from scratch:

1. Click the blue **+ New session** button at the top of the left panel, just below the title.
2. A small box asks what to do:
   - **Start new**: clears all data, graphs and settings, and goes back to an empty 2×2 figure.
   - **Save first**: saves the current work as a session file first (see *How to save*). Then click **New** again.
   - **Cancel**: nothing changes.

Starting a new session **never changes your saved session files**. You can open them again any time with **Load session**.

> Changing or removing data in Plot does not change a saved `.json` file either. A session file only changes when you save over it.

### How to see which session is open

After loading, Plot shows the session in two places:

- The **top bar**, for example: `· Session: Fig3_magnetisation_U4.json (saved 2 Dec 2026, 13:45)`
- The **status line**, briefly: `Session loaded: Fig3_magnetisation_U4.json`

The name shown is the **file name you opened**, so it is still correct if you renamed the file on your computer. The date is when the session was saved. Older session files have no date, so only the name is shown.

If you choose a `.json` file that is not a Plot session, nothing is loaded and the status line says so. Your current work stays as it was.

---

## 10. Writing labels with LaTeX

Put maths between **dollar signs** `$ … $`. Text outside the dollars stays normal (upright).

| You type | You get |
|---|---|
| `$T$ (K)` | *T* (K) |
| `$M$ (emu g$^{-1}$)` | *M* (emu g⁻¹) |
| `$\chi^{-1}$ (mol emu$^{-1}$)` | χ⁻¹ (mol emu⁻¹) |
| `$E - E_F$ (eV)` | *E* − *E*<sub>F</sub> (eV) |
| `$\rho$ ($\mu\Omega$ cm)` | ρ (μΩ cm) |
| `spin $\uparrow$` | spin ↑ |

- **Without dollar signs**, the label is plain text. You can still use `x<sup>2</sup>` for a superscript and `x<sub>i</sub>` for a subscript.
- The **B** and **I** buttons also work with LaTeX labels.
- **Legend names** and **reference-line labels** can use LaTeX too.
- In **legend names**, simple LaTeX (subscripts, superscripts, Greek letters, arrows and common symbols such as `\pm`, `\times`, `\mathrm{…}`) is drawn as normal text in the figure's font. This keeps legends the right size in every browser; Firefox otherwise cuts LaTeX legend entries short. Anything more complex (for example `\frac`) is drawn with full LaTeX as before.
- As in LaTeX, letters inside `$…$` are italic. For element names write them upright: `$\mathrm{Ti}_{3d}$` or `Ti$_{3d}$` gives Ti<sub>3d</sub>.
- LaTeX parts are drawn at the same size as plain text, so labels and legends that mix both look even.
- Dollar signs must come in pairs. A text with a single `$` (for example `price $5`) is shown as plain text.

---

## 11. Tips, limits and problems

**Tips**

- Use **Preset → Double column 17.8 cm** for a full-width figure in most journals.
- If a label is cut off at the edge, increase the **Margin** (L, R, T or B).
- If tick numbers look crowded, lower **Major ticks** or set **X step / Y step**.
- To shift all curves of a graph, use the graph's **X offset / Y offset**.
- Use **Duplicate** to quickly add a similar curve from another column or file.
- **Fit to window** (top right) scales the preview to your screen. Click again for real size (100%). Zooming, the cursor position and measuring work at any preview size.

**Known limits**

- The browser does **not** show the folder or full path of a loaded data file. Use the **#numbers** to tell same-name files apart.
- Choosing the save folder works in **Chrome and Edge**. Firefox and Safari save to the download folder.
- Exports can only use fonts that are **installed on your computer**.
- Curves with more than 1,500 points are drawn with your graphics card in the preview, so the page stays fast with tens of thousands of points. Exported files are still drawn normally and stay sharp (vector PDF and SVG).
- With very many points, a vector PDF or SVG becomes large (for example about 17 MB for 4 × 10,000 points with markers). For such data use **Line only**, or export as **PNG**.
- Very large files (millions of rows) can still make the page slow.
- The maximum is **26 graphs** in one figure, (a) to (z).

**Problems?**

| Problem | Solution |
|---|---|
| "No numeric columns found" | Check that the file has numbers in columns. Comment lines must start with `#`, `%` or `!`. |
| A curve does not appear | Check the **File**, **X col** and **Y col**, and that **show** is ticked. |
| Log axis is empty | A log scale cannot show zero or negative values. |
| Wrong font in vector PDF | Use Times New Roman, Arial/Helvetica or Courier, or export as PNG / raster PDF. |
| Save session shows a small box, not a folder window | You are using Firefox or Safari. Use Chrome or Edge to choose a folder. |
| Plot shows "The plotting library could not load" | `Plot_online.html` and the website need internet. Without internet, use `Plot.html`. |
