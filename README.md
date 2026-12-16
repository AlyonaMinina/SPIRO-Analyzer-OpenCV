<h1>
  <img src="https://github.com/AlyonaMinina/SPIRO-Analyzer/blob/main/SPIRO%20Analyzer%20Open%20CV/spiro_preview.png?raw=true" width="64" align="center">
  SPIRO Analyzer
</h1>

<br>
A semi-automated software combining the previously separated <a href="https://github.com/jiaxuanleong/SPIRO.Assays">ImageJ macro and R scripts of SPIRO assays</a> into a single GUI that uses OpenCV. The new version extends SPIRO's capabilities to <b>comprehensive seed-to-seedling phenotyping</b>, encompassing seed germination, root growth and shoot growth assays. 

The root growth assay has been expanded from tracking only the primary root to measuring primary, lateral and adventitious root lengths, as well as total root system length and the number of non-primary roots for each seedling. Furthermore, the new root and shoot growth assays support normalization of growth measurements to a user-defined frame in the time-lapse sequence, enabling accurate, automated growth quantification in experiments initiated after seed germination or in cases where germination could not be detected due to technical issues (e.g. scratches on the agar surface). All assays provide quantitative outputs in the form of CSV files, line and bar charts, and live charts displaying quantitative measurements alongside time-lapse images with segmentation masks.<br>

<p align="center">
<img src="https://github.com/AlyonaMinina/SPIRO-Analyzer-OpenCV/blob/main/Files/1.png?raw=true" width="600">
<img src="https://raw.githubusercontent.com/AlyonaMinina/SPIRO-Analyzer-OpenCV/main/Files/seed%20germination%20live%20chart.gif" width="600" >
 </p>
  
<br>
<br>

The Info tab in SPIRO Analyzer explains in more detail how each measurement is made, with links to the relevant papers.<br>
<br>
New to SPIRO Analyzer? Install it as described under "How to start SPIRO Analyzer" further down, then follow the two sections right below.<br>
<br>

<details>
<summary> Before you start: which folder to open </summary>
<br>

SPIRO Analyzer opens the experiment folder that SPIRO creates. It needs the experiment folder containing all SPIRO images for the selected experiment. Inside it there is one folder per plate, named plate1, plate2 and so on, each holding that plate's images:

    My experiment            <- open this folder
    ├── plate1
    │   ├── plate1-20250301-143000-day.png
    │   ├── plate1-20250301-150000-night.png
    │   └── ...
    ├── plate2
    └── ...

- Open the folder that contains the plate folders, not a plate folder itself and not a single image.
- Keep the image names as SPIRO wrote them: the plate number, date, time and day or night are read from the names.
- SPIRO Analyzer saves its results into a new folder called Analysis inside the experiment folder, so the experiment folder must be on a drive you can write to (copy it from a read-only drive first).
</details>

<details>
<summary> Quick start: your first analysis </summary>
<br>

A ROI (region of interest) is a rectangle you draw on a plate around the seeds or seedlings of one test group, for example one genotype or one treatment. Everything inside it is analyzed as that group.

1. **Open the experiment.** In the Image preparation tab, click "Open experiment" and choose the experiment folder. Wait until the bar at the bottom of the window is full: the images are being loaded.
2. **Check the scale.** Under Scale calibration, check that the line lies along the scale bar on the plate. If not, move its ends and click "Apply". All lengths and areas depend on this.
3. **Correct for drift (recommended).** Plates can shift slightly during a long time-lapse. Click "Run drift correction", compare the original and corrected images, and tick "Use corrected data for analysis" if the corrected images look steadier.
4. **Germination assay.** In the Seed germination tab:
   - select a plate;
   - click and drag on the plate to draw a ROI around each group's seeds; double-click a group in the list to give it a name;
   - if the plates differ in treatment but share group names (for example the same genotypes on one plate per treatment), tick "Indicate condition separately from the group name". A Condition column appears beside the group names: click a group's Condition, type a condition or pick one used before, and press Enter. Groups on the plate without a condition take it too. Charts then show one panel per condition, and groups are compared within each condition;
   - click "Detect seeds" and check that every seed is found;
   - click "Track germination".
   
   Repeat for the other plates. The results are saved automatically.
5. **Roots or shoots assays.** In the Root system growth or Shoot system growth tab, select a plate. The groups from the germination tab appear by themselves; enlarge the rectangles if the roots or shoots grow beyond them. Choose the time point that counts as 0 h, then click "Track root systems" or "Track shoot systems".
6. **Look at the results.** In each tab, switch the menu above the plate image from "Plate view" to "Sample list", "Curve chart", "Bar chart" or "Live chart". In the root and shoot tabs, the menu after "for" chooses what is shown: the whole Experiment, one plate, or one group on a plate. Or open the Analysis folder inside the experiment folder (see "Where the results are saved" below).

Tracking can take several minutes per plate. The bar at the bottom of the window shows the progress: the program has not frozen while it moves.

Your work is saved as you go. When you open the same experiment folder again, SPIRO Analyzer asks whether to continue where you left off.
</details>

<details>
<summary>Image preparation </summary>

Image preparation (called preprocessing in earlier SPIRO versions) gets the time-lapse ready for analysis. Here you can load an experiment, adjust dates and time stamps, correct for drift, set the scale in cm and crop out unnecessary image area.

**Step-by-step**

**Open the time-lapse**
- Open an experiment folder or load a saved session.
- SPIRO Analyzer reads plate numbers, timestamps and day or night labels from SPIRO filenames.
- Experiment information shows the frame counts for each plate. Here you can also edit the experiment start time stamp ("Edit experiment start…"). This shifts the timestamps in the image filenames and file times by the same amount, preserving the intervals between images. This is useful if the experiment was run on a SPIRO with an unsynchronized clock.
<br>

**Calibrate the image scale in cm**
- The 3D printed scale bar is detected automatically.
- Scroll up and down to zoom in and out on the preview image.
- The line indicating the scale bar estimate can be adjusted manually. The adjustment is applied after you click "Apply".
- The same scale is applied to all images in the opened experiment folder.
<br>

**Align, crop and save**
- Drift correction aligns each plate’s frames to a reference frame.
- Compare the original and corrected images side by side, then tick "Use corrected data for analysis" if the alignment looks right.
- "Crop the image" sets one area for the whole experiment: tick it and drag the frame on the corrected image. "Apply" shows the previews cropped; "Edit crop" shows the whole frame again. The germination, root and shoot tabs then open in "Cropped view", live charts of all groups show only this area, and saved image stacks are cropped to it. Cropping changes what is shown and saved, not the measurements, and the original images are kept.
- "Save" stores the session and can export the corrected images, with night images optionally in greyscale. Choose the format:
  - TIFF: one stack per plate at full resolution, calibrated in cm, for measuring in ImageJ/Fiji;
  - MP4: a video per plate, at most 1920 px wide or high, 10 frames per second, for slides and talks;
  - GIF: an animation per plate, at most 720 px, 10 frames per second, for web pages and e-mail. GIFs are several times larger than MP4s: crop to the area you need.
<br>

**Troubleshooting**
- Lengths or areas look too large or too small: check the calibration. If "Autodetect scale bar" picked the wrong object, enter the value in "Override (px/cm)", or align the line with the 1 cm scale bar.
- Plants jump between frames or traces drift off the roots: run drift correction, compare the two previews and tick "Use corrected data for analysis". If the alignment is poor, choose another Reference frame and run it again.
- Times are shifted, for example because the SPIRO clock was wrong: use "Edit experiment start…". It moves all timestamps by the same amount, so the intervals between images stay the same.
- A plate is missing or has too few frames: check Experiment information. Plates and times are read from the filenames, so renamed files may not be found.
</details>


<details>
<summary>Seed germination </summary>
Detect seeds per group per plate and track their germination.
<br>
<br>

**Step-by-step**
- Select a plate to be analyzed (you can analyze all or some plates, in any order).
- Draw and name test groups.
- Trim the time-lapse if needed.
- Click "Detect seeds" and review their positions and masks in the Plate view. Seeds and seedlings are numbered within each group in reading order: rows top to bottom, each row left to right. The numbers follow when seeds are added or removed.
- Use Segmentation settings to adjust sensitivity, if necessary.
- Click "Track germination". The results are saved automatically.

**How germination is detected**
<br>
SPIRO Analyzer compares each seed perimeter to its early baseline. It looks for a protrusion beyond the original seed contour that stays in the same direction while the perimeter exceeds the chosen threshold. Once that pattern persists for the selected number of consecutive frames, SPIRO Analyzer reports the first frame in that sequence as the germination time.

**How to read the results**
<br>
The germination table reports the confirmed frame and elapsed hours. The curves show the estimated percentage germinated over time. Seeds without a detected event contribute through their last usable frame. The seed measurements CSV includes contour area in cm² and perimeter in cm when calibrated. In the Sample list, untick "Include" to leave a seed out of the curves, T50 and statistics; the saved per-seed file keeps it, marked excluded.

**Final germination and T50**
<br>
Final germination is the percentage of analyzed seeds that germinated by the end of the time-lapse. T50 is the time until half of the seeds that germinate have germinated (Coolbear et al. 1984), so it measures germination speed apart from how many seeds germinate. The T50 file gives each group's T50 with a 95% confidence interval and letters comparing the groups: groups sharing a letter have no statistically detected difference.

**Live chart**
<br>
Plays the plate time-lapse beside the germination curve; the frame slider moves both. Seeds are ringed in red until they germinate and in green from the germination frame on. All three tabs share the same live chart: "Group" chooses the seeds (one group is shown cropped to it) and "Style" whether the curves are complete with a moving cursor ("Cursor") or are drawn as the frames play ("Draw over time"). The chart covers the analysed frames. Nights are shaded grey and labelled "Night". "Export GIF / MP4", under the image, saves what the view shows, optionally with night frames in greyscale.

**Troubleshooting**
<br>
Change Segmentation settings, then check the result in the Plate view before you track. "Reset to defaults" restores them, and "Load from saved results…" reuses the settings of an earlier run.
- Seeds are missed or their masks are too small: move Mask sensitivity towards Fainter tissue. Masks take in agar, dust or neighbours: move it towards Stricter.
- Masks include a bright ring of moisture around the seed: raise Ignore moisture halo.
- Seed outlines are ragged, so noise looks like a protrusion: raise Seed outline smoothing.
- Germination is called too early (swelling, moving seeds, condensation): raise "Consecutive frames to confirm" or "Minimum perimeter (× baseline)". Called too late, or missed for small radicles: lower them.
- Seeds move or the plate shifts: use drift-corrected data (Image preparation).
- Seeds outside the test groups are detected, or seeds are missing: redraw the groups so that they cover only the seeds to analyze. Trim the frame range to leave out frames before sowing or after the plate was disturbed.
- Seed numbers change after a seed is added or removed or a group is redrawn: seeds are always numbered in reading order within their group. Results stay with the seed and the tabs show its current number; save results again to update saved files.
- A single seed or frame is wrong: review it in the Plate view and with "Save masks for debugging".
</details>

<details>
<summary>Root system growth</summary>

**Step-by-step**
- Select a plate.
- Click and drag to draw a ROI for each test group. If you ran the germination analysis, its groups are loaded automatically; you can adjust the ROI size to fit the roots.
- If needed, adjust the frame range.
- Choose what growth is normalized to, that is, which time point counts as 0 h: the germination event detected for each seed (requires the germination analysis to be done first), or any frame you pick ("User-defined time point"). Frames before it get negative times.
- Detect and review seedlings: where tracking starts on each seedling. Plates with germination results use their germination seeds. Otherwise "Detect seedlings" finds them in the first day frame of the range, or takes them over from the shoot tab when it starts at the same frame. In the Plate view, click a seedling to remove it, right-click to add one.
- Click "Track root systems".
- Segmentation settings (optional, the last step): the defaults suit most plates. If a result looks wrong, preview segmentation on the current frame to compare settings such as Local median and Rolling ball, then track again. The few settings most images need are shown; the others are in the collapsed Advanced settings section, marked (changed) when any of them differs from its default.
<br>

**How roots are quantified**
<br>
SPIRO Analyzer traces the main root from the root/shoot border. In daylight images it follows the stem down from the leaves and places the border where three cues agree best: the green-yellow hypocotyl turns into the white root, the stem widens into the hairy collet, and it often bends. The cues are weighted after borders marked by hand on 160 seedlings from three experiments (mean deviation about 0.4 mm). At night the border stays where it was in the last daylight image. The hypocotyl is counted as shoot, not root. It uses connections and previous frames to identify branches. Each traced centerline is smoothed along its length over about 0.2 mm before it is measured, so pixel steps and small jitter within the root width do not add length; the preview draws the smoothed line. It sums the distance along each centerline in centimeters and reports primary length, summed lateral length, summed adventitious length, and total length. The total uses the components you select. With time-lapse constraints enabled, each frame's trace is used when it runs along the root traced before. The upper part set by *Upper root moved by the shoot* (2.5 cm by default) is left out of that check, as the shoot can push or lift it from the agar. A tip that is too faint to trace in one frame keeps its earlier trace. Roots slide on the agar as plants grow, so after a gap in imaging the root may lie up to twice as far from its earlier course and still be followed, and its growth limit counts from when it was last seen. The root/shoot border is fixed in the tissue and only wobbles as the crown lifts from the agar: when a daylight trace starts more than 1 mm lower along the root traced before, and the skipped stretch is covered by the shoot but is not clearly greener than the root below it, the earlier top is kept (a leaf lying against the upper root). Laterals emerge from mature tissue, leave the primary towards its tip or sideways, and grow, so a branch is removed from every frame when it is first seen on the young part near the primary tip, points back towards the seed, or grows less than set in Laterals must grow in their first 24 h (0.5 mm by default); these are background beside the tip, crossing roots of neighbouring seedlings, or stubs. Laterals first seen in the last 24 h of a run are not judged on growth. The young part is what the primary grew in the 24 h before, at most *No new laterals near the primary tip* (10 mm by default): a primary that stopped growing, as after agravitropic growth, can carry laterals up to its tip. A long root growing down from the crown beside a primary that grew down is an adventitious root even where it shares the outline of the primary; a trace that mostly runs along the shoot is a leaf edge and is not counted, nor is one that leads up or sideways from the crown rather than down (a leaf or petiole, also at night). *Use lateral roots as landmarks for the primary root* (Advanced settings, off by default) keeps the primary trace from running along an established lateral where the two touch. Thin straight lines that appear across part of a single image (camera readout glitches) are removed before tracing. A root that grows into the plate rim or holder is cut free from it and still measured. Lateral root count is the number of resolved lateral traces on each seedling. The Curve chart count curve sums usable seedling counts, while the Bar chart shows mean count per seedling.
<br>

**Fill night gaps**
<br>
Off by default. When a root length could not be measured in night frames, Fill night gaps between measured frames draws a straight line in time from the measured frame before the gap to the one after it. Each root category is filled on its own, only when it was measured on both sides, and never across a day frame or an overlap with another seedling; measured values are never replaced. Filled values are listed in separate night_filled columns of the measurements CSV, drawn dashed on individual seedling charts, and included in group means and statistics. Root growth follows a day/night rhythm, so a filled night shows the average growth over that night, not its course: compare results with and without filling. Switching it needs no new tracking.
<br>

**Touching seedlings and root crossings**
<br>
When the leaves or roots of neighbouring seedlings touch, they form one object in the image. SPIRO Analyzer divides it between the seedlings, starting from each seedling's base and its trace in the previous frame, so each root, including new growth at its tip, is measured on its own. Frames where the object cannot be divided are marked overlapping_seedlings. With time-lapse constraints enabled, a root length missing after a detected overlap can be estimated from recent growth rates of three reliable observations of each previously tracked root, for up to two typical frame intervals or four hours, whichever is shorter. The measurements CSV lists estimates separately, and individual seedling plots show them with a dashed line. Visible laterals and previously tracked laterals that are hidden at the crossing are reported separately. Group statistics use measured values only.
<br>

**Time reference**
<br>
Choose the detected germination event for each seedling or a frame to use as time zero. Use a selected frame for time-lapses that start with seedlings. Roots and shoots share the reference. A plate override changes it for that plate in both tabs. Changing the reference shifts the time axis and keeps each frame’s measurement.
<br>

**Growth curves and bar charts**
<br>
Choose what a chart or the Sample list covers in the menu after "for": the whole Experiment, one plate, or one group on a plate. A group shows each seedling as a thin line with the group mean in bold, and its bars carry a dot per seedling. For length, area and colour, the Curve chart shows group means with 95% confidence bands when at least three seedlings contribute. Bars show the group mean ± standard deviation at 24, 48, 72 hours and subsequent available intervals. Missing observations are left out. Tukey HSD compares groups within each time point. Groups sharing a letter have no statistically detected difference at that interval. For lengths and shoot area, tick "Growth rate" beside the measurement to chart how fast it grows, in mm/h for roots and mm²/h for shoots. On the Curve chart each seedling's rate is the slope of its values over 6-hour windows, and groups show the mean of those rates. On the Bar chart each bar is the growth over one 24-hour interval (0–24 h, 24–48 h, …) divided by 24; if a seedling is first measured a few hours into the interval, its growth is counted from then. Rates can dip below zero where tracing is noisy.
<br>

**Live chart**
<br>
Plays the plate time-lapse beside a growth chart of one measurement, laid out as in the germination tab, with "Measurement" to choose what is plotted and "Show masks" to draw the traces (the layers ticked in the Plate view). "Growth rate" shows a length as its growth rate, as on the Curve chart; it is the same setting as there. All groups shows group means; one group shows each seedling, with its marker in the colour of its line. "Export GIF / MP4" saves the animation.
<br>

**Review and save results**
<br>
The Sample list shows the seedlings of the experiment, a plate or a group (choose after "for") with their group, condition and number. Untick "Include" to leave a seedling out of every measurement, chart and statistic of this tab, for example a plant that touches the plate edge or another plant. Tracking saves results for the plates processed so far. Use "Save results" after editing the time reference or the seedling selection to update the CSVs and charts.
<br>

**Troubleshooting**
<br>
Try a change with "Apply to current frame" on a few typical frames (a day and a night frame, early and late) before tracking the whole plate. "Reset to defaults" restores the settings, and "Load from saved results…" reuses those of an earlier run. The Advanced settings suit standard Arabidopsis plates; change them for unusual lighting, cameras or roots.
- Faint or thin roots, root tips or laterals are broken or missing: move Mask sensitivity towards Fainter tissue. Agar, scratches or condensation are traced as roots: move it towards Stricter.
- Dust and small specks join the traces: raise "Remove specks smaller than".
- Uneven lighting leaves dark or bright patches in the mask: in Advanced settings, try the other Background method, or change Background scale or Rolling ball radius (smaller follows local shading, larger only broad shading). Rough mask edges: raise Root edge smoothing.
- Root length drops or jumps between frames: keep "Apply time-lapse constraints" ticked. If a fast-growing root is cut short, raise Maximum root growth; if a crossing root is added to the tip, lower it.
- After a gap in imaging the root keeps its earlier length for a few frames: it moved farther than twice its usual tolerance, and the new trace replaces it after "Keep lateral/adventitious roots seen in" frames. Growth over the whole gap is allowed, so no setting needs to change.
- The upper root moves with the shoot and the trace restarts from the wrong place: raise "Upper root moved by the shoot". New growth of wavy, curling or agravitropic tips is not followed: raise Growing tip zone, the part near the tip that may change course between frames.
- The primary root runs into a lateral that lies alongside it: tick "Use lateral roots as landmarks for the primary root".
- A leaf droops onto the upper root: check where the trace starts in those frames. A leaf that tints the root green can move the start below the true root/shoot border, so the primary is too short from then on; if it stays wrong, leave that seedling out in the Sample list.
- Short false laterals appear and vanish: raise "Keep lateral/adventitious roots seen in" or "Laterals must grow in their first 24 h". Background near the primary tip is counted as laterals: raise "No new laterals near the primary tip". Real laterals are removed (short or slow roots, mutants, laterals close to the tip): lower these settings or set them to Off. A primary that has stopped growing keeps laterals up to its tip without any change.
- A root from the crown is counted as adventitious in some frames and lateral in others: it can join the primary at the crown in one frame and lower down in another. Compare total root length, which includes both, or check both columns in the saved measurements.
- Night frames lack lengths while day frames are fine: tick "Fill night gaps between measured frames" and compare the results with and without it.
- The total length should leave out a root category: change "Include in total" and click "Recalculate total length"; no new tracking is needed.
- Two roots lie alongside each other: the shared stretch is given to one seedling, so the other is too short in those frames. Trim the frame range, or leave one of them out in the Sample list.
- One seedling is measured wrongly throughout: untick its "Include" in the Sample list. Trim the frame range to leave out frames after the roots reach each other.
- Curves start at different times: change the time reference. "Save masks for debugging" shows what was segmented in each frame.
</details>


<details>
<summary> Shoot system growth </summary>

**Step-by-step**
- Select a plate.
- If needed, adjust the frame range.
- Create or adjust a ROI for each test group. If the germination or root analysis was done, its ROIs are loaded automatically.
- Use the shoot outline in the preview to review segmentation.
- Click "Track shoot systems".
<br>

**Shoot area**
<br>
The shoot includes the hypocotyl and ends at the root/shoot border, where the green-yellow hypocotyl turns into the white root. SPIRO Analyzer counts the pixels in the shoot mask and converts them to projected area in µm². A change in leaf angle or overlap can change the visible area. Night area estimates can use recent daylight outlines as a guide.
<br>

**How colour is quantified**
<br>
Green/red ratio is the mean green intensity divided by the mean red intensity inside the whole shoot mask. Green/blue ratio divides the same mean green intensity by the mean blue intensity. Both are measured on daylight frames only. If a 24-hour endpoint falls at night, SPIRO Analyzer uses the closest daylight frame and keeps the nominal endpoint label. All curve charts and live charts, for every assay, shade the nights grey, as the legend explains. Since germination, each seedling has its own time zero, so the shading marks only the hours when every seedling in the chart was in the dark.
<br>

**How to read the colour ratios**
<br>
A higher ratio means a greener shoot, for example from more chlorophyll. A lower ratio has several possible causes, and the two ratios together hint at which one: chlorosis (yellowing) lowers green/red while green/blue changes little; anthocyanins (purple shoots), senescence and browning usually lower both. Lighting and camera settings change the values, so compare groups within an experiment rather than absolute values between SPIROs.
<br>

**Time reference**
<br>
Choose the detected germination event for each seedling or a frame to use as time zero. Use a selected frame for time-lapses that start with seedlings. Roots and shoots share the reference. A plate override changes it for that plate in both tabs. Changing the reference shifts the time axis and keeps each frame’s measurement.
<br>

**Growth curves and bar charts**
<br>
Choose what a chart or the Sample list covers in the menu after "for": the whole Experiment, one plate, or one group on a plate. A group shows each seedling as a thin line with the group mean in bold, and its bars carry a dot per seedling. For length, area and colour, the Curve chart shows group means with 95% confidence bands when at least three seedlings contribute. Bars show the group mean ± standard deviation at 24, 48, 72 hours and subsequent available intervals. Missing observations are left out. Tukey HSD compares groups within each time point. Groups sharing a letter have no statistically detected difference at that interval. For lengths and shoot area, tick "Growth rate" beside the measurement to chart how fast it grows, in mm/h for roots and mm²/h for shoots. On the Curve chart each seedling's rate is the slope of its values over 6-hour windows, and groups show the mean of those rates. On the Bar chart each bar is the growth over one 24-hour interval (0–24 h, 24–48 h, …) divided by 24; if a seedling is first measured a few hours into the interval, its growth is counted from then. Rates can dip below zero where tracing is noisy.
<br>

**Live chart**
<br>
Plays the plate time-lapse beside a growth chart of one measurement, laid out as in the germination tab, with "Measurement" to choose what is plotted and "Show masks" to draw the shoot outlines. "Growth rate" shows the shoot area as its growth rate, as on the Curve chart; it is the same setting as there. "Export GIF / MP4" saves the animation.
<br>

**Review and save results**
<br>
The Sample list shows the seedlings of the experiment, a plate or a group; untick "Include" to leave a seedling out of every measurement, chart and statistic of this tab. Results include per-seedling data, group summaries and the available charts.
<br>

**Troubleshooting**
<br>
Check a change with "Apply to current frame" on a day and a night frame before tracking the plate.
- Pale, yellowing or purple leaves are left out of the shoot: move Green tissue sensitivity towards Pale or yellowing. Agar, algae or reflections are counted as shoot: move it towards Clearly green.
- Shoot outlines are too small or too large overall: change Mask sensitivity.
- Small specks are added to the area: raise "Remove specks smaller than".
- Area jumps when leaves of neighbouring seedlings touch: trim the frame range, or leave those seedlings out in the Sample list.
- Colour ratios differ between experiments: compare groups within an experiment, as lighting and camera settings change the values.
- Curves start at different times: change the time reference. "Save masks for debugging" shows what was segmented in each frame.
</details>

<details>
<summary> Combined analysis </summary>

**Step-by-step**
- Select the assay and add experiments with saved results.
- Choose a results folder for each experiment and review which plates and groups to include.
- Giving groups the same combined name pools them for comparison.
- For growth, choose a common time reference and optionally limit the analysis to the shortest time-lapse.
- Click "Build charts", then "Save combined results".
<br>

**How groups are compared**
<br>
Growth comparisons use either individual seedlings or plate averages at each time point. Choose the unit that received the treatment. If the treatment was applied to whole plates, seedlings within each plate are subsamples. Germination uses the same T50 as the Seed germination tab. Each group can also be shown per experiment, to spot differences between SPIROs.
<br>

**Time axis**
<br>
For roots and shoots, choose the time reference the experiments were saved with. Saves hold only the reference chosen in the root or shoot tab, so the tab switches to the other one when no experiment has the current one. Experiments saved with a different reference are left out, with a warning.
<br>

**Save and repeat a comparison**
<br>
"Save combined results" exports data, statistics, charts as PNG and PDF, and a summary. The saved recipe records the input results and group selections, so you can reopen the same comparison with "Load recipe…".
<br>

**Troubleshooting**
- An experiment is missing from the list of results: save its results in the germination, root or shoot tab first, then add it with "Add experiment…". "Use results from" picks an earlier save; the newest is used otherwise.
- An experiment is left out with a warning: it was saved with another time reference. Change "Time measured from", or save it again with the matching reference in the root or shoot tab.
- The same treatment appears as separate groups: give the groups the same combined name with "Rename…". Use "Exclude" for plates or groups that should not be compared.
- Groups appear as "group · condition": the experiment was saved with conditions kept apart from group names, so conditions are not pooled. Rename them to pool them.
- Curves end at different times: tick "Limit to the shortest time-lapse".
- p-values look too small when whole plates were treated: compare using Plate averages.
- Change the order and colours of groups in "Chart order and colours". "Load recipe…" reopens a saved comparison.

</details>

<details>
<summary> Where the results are saved </summary>

Everything is saved inside the experiment folder, in a folder called Analysis:
- Germination, Root system and Shoot system: one folder per save, named with the date and time and the plates it holds. Results are saved after every tracking run, with "Save results", and when you move on to another plate after changing the previous one. A save that only adds to the newest earlier save (same settings, same results for the plates already saved) replaces it, so analysing plate after plate gives one complete save. Any other save gets a new folder, so earlier results are kept. Root and shoot saves hold a folder for each time reference used: "Normalized to the selected frame" and "Normalized to the germination time".
- Time-lapse stacks: the drift-corrected TIFF stacks, GIFs or MP4 videos.
- Working session: lets SPIRO Analyzer reopen the experiment where you left it.
- .tracking cache: each tracked plate, so a closed or crashed session needs no re-tracking. Reopening the experiment or its last session brings back the masks and charts of every plate whose images, groups and settings are unchanged. Results tracked by an earlier version of SPIRO Analyzer are brought back too, and the tab's status line says that tracking again would update them. The cache can be deleted to save space.

When you close SPIRO Analyzer with results that changed since the last save, it asks whether to save them first.

Inside each save, the folder Session parameters holds the settings used, so the analysis can be repeated.
</details>

<br>
<br>

<h3>
  <img src="https://cdn.jsdelivr.net/gh/devicons/devicon@latest/icons/windows11/windows11-original.svg" width="22">
  How to start SPIRO Analyzer on Windows
</h3>

<details>
<summary> STEP 1. Install Python (needed only once) </summary>
<br>

1. Go to https://www.python.org/downloads/
2. Click the yellow "Download Python" button and run the file you downloaded.
3. If the installer shows a box "Add python.exe to PATH", tick it.
   This is important: without it, the commands below are not found.
4. Click "Install Now" and wait until it says the installation was successful.
   If a window asks whether to continue setting up Python, answer Yes.
</details>

<details>
<summary> STEP 2. Install the packages SPIRO Analyzer needs (needed only once)</summary>
<br>

1. Download this repository (green "Code" button at the top of this page, then "Download ZIP"),
   unzip it and open the "SPIRO Analyzer Open CV" folder in File Explorer.
2. Click once in the address bar at the top of the window (where the folder
   path is shown), type  cmd  and press Enter.
   A black Command Prompt window opens, already pointing at this folder.
3. Copy this line, paste it into the black window (right-click pastes) and
   press Enter:

       python -m pip install -r requirements.txt

4. Wait until it finishes. It downloads several packages and can take a few
   minutes. It is done when the blinking cursor appears again after a line
   starting with "Successfully installed".
</details>


<details>
<summary> STEP 3. Start SPIRO Analyzer (every time) </summary>
<br>

1. Open the "SPIRO Analyzer Open CV" folder, click in the address bar, type
   cmd  and press Enter, as in step 2.
2. Type this line and press Enter:

       python spiro_analyzer_openCV.py

3. The SPIRO Analyzer window opens after a few seconds.
   Keep the black window open while you work: closing it closes the program.
</details>

<details>
<summary> Troubleshooting </summary>
<br>

- "python is not recognized as an internal or external command",
  or the Microsoft Store opens when you type python<br>
    Windows cannot find Python. Try the same commands with  py  instead of
    python  (for example  py spiro_analyzer_openCV.py ). If that does not
    work either, run the Python installer again, choose "Modify" or reinstall,
    tick "Add python.exe to PATH", then close the black window and open a
    new one.

- "No module named ..." (for example "No module named cv2")<br>
    The packages are missing. Do step 2 again.

- "can't open file ... spiro_analyzer_openCV.py"<br>
    The black window is not pointing at the SPIRO Analyzer folder. Open it
    from the folder's address bar as described in step 3.

- The program stops with an error<br>
    Copy the text from the black window and send it to the person who gave
    you SPIRO Analyzer.
</details>
<br>
<br>

<h3>
  <img src="https://cdn.jsdelivr.net/gh/devicons/devicon@latest/icons/apple/apple-original.svg" width="22">
  How to start SPIRO Analyzer on macOS
</h3>
<details>
<summary> STEP 1. Install Python (needed only once) </summary>
<br>

1. Go to https://www.python.org/downloads/
2. Click the yellow "Download Python" button and open the .pkg file you
   downloaded.
3. Click through the installer (Continue, Agree, Install) and enter your
   Mac password when asked.
   Use this installer from python.org, not Homebrew: Homebrew's Python
   usually cannot show the SPIRO Analyzer window.
</details>

<details>
<summary> STEP 2. Install the packages SPIRO Analyzer needs (needed only once) </summary>
<br>

1. Download this repository (green "Code" button at the top of this page, then "Download ZIP")
   and unzip it. It contains the "SPIRO Analyzer Open CV" folder.
2. Open Terminal: press Command-Space, type  Terminal  and press Return.
3. In Terminal, type  cd  followed by a space (do not press Return yet).
4. Drag the "SPIRO Analyzer Open CV" folder from Finder into the Terminal
   window. Its path appears after "cd ". Now press Return.
   Terminal now points at this folder.
5. Copy this line, paste it into Terminal (Command-V) and press Return:

       python3 -m pip install -r requirements.txt

6. Wait until it finishes. It downloads several packages and can take a few
   minutes. It is done when the prompt (ending in % or $) appears again
   after a line starting with "Successfully installed".
</details>

<details>
<summary> STEP 3. Start SPIRO Analyzer (every time) </summary>
<br>

1. Open Terminal and point it at the folder, as in step 2, points 2-4.
2. Type this line and press Return:

       python3 spiro_analyzer_openCV.py

3. The SPIRO Analyzer window opens after a few seconds.
   Keep Terminal open while you work: closing it closes the program.
4. The first time you open images in Desktop, Documents or Downloads, macOS
   asks whether Terminal may access that folder. Click "Allow", otherwise
   the experiment cannot be loaded.
</details>


<details>
<summary> Troubleshooting </summary>
<br>

- "command not found: python3", or a window offers to install
  "command line developer tools"<br>
    Python from python.org is not installed. Do step 1, then close
    Terminal and open it again.

- "No module named ..." (for example "No module named cv2")<br>
    The packages are missing. Do step 2 again.

- "error: externally-managed-environment"<br>
    Terminal is using Homebrew's Python instead of the python.org one.<br>
    Install Python from python.org (step 1), then close Terminal, open it
    again and repeat step 2.

- "No module named '_tkinter'"<br>
    This Python cannot show windows. Install Python from python.org
    (step 1), then close Terminal, open it again and repeat steps 2 and 3.

- "can't open file ... spiro_analyzer_openCV.py"<br>
    Terminal is not pointing at the SPIRO Analyzer folder. Repeat step 2,
    points 2-4.

- The program stops with an error<br>
    Copy the text from Terminal and send it to the person who gave you
    SPIRO Analyzer.
</details>
<br>
<br>

<h3>Updating to a new version</h3>

<details>
<summary> Windows and macOS </summary>
<br>

1. Download and unzip the repository again, as in step 2.
2. Run the "pip install" line of step 2 again, with the black window (Windows) or Terminal (macOS)
   pointing at the new "SPIRO Analyzer Open CV" folder: a new version may need new packages.
3. Start SPIRO Analyzer from the new folder (step 3). You can delete the old folder.

Your previous analyses are not lost: all analyses are saved inside the corresponding experiment folder, not in the SPIRO Analyzer folder.
</details>
