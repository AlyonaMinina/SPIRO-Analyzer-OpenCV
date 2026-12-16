"""User-facing guide to the measurements available in SPIRO Analyzer."""


GROWTH_TIME = (
    'Time reference',
    'Choose the detected germination event for each seedling or a frame to use as time zero. '
    'Use a selected frame for time-lapses that start with seedlings. Roots and shoots share the reference. '
    'A plate override changes it for that plate in both tabs. Changing the reference shifts the time axis '
    'and keeps each frame’s measurement.',
)

GROWTH_LIVE = (
    'Live chart',
    'Plays the plate beside a growth chart of one measurement; the frame slider moves both. It is laid out as '
    'in the germination tab, with Measurement to choose what is plotted and Show masks to draw the traces (the '
    'layers ticked in the Plate view). Growth rate shows a length or area as its growth rate, as on the Curve '
    'chart; it is the same setting as there. All groups shows group means on the plate. One group shows each '
    'seedling, with the image cropped to the group and each marker in the colour of its line. The time axis '
    'counts hours since the selected frame, so one cursor marks the frame for every seedling; the chart covers '
    'the analysed frames. Style shows the complete curves with a moving cursor (Cursor) or draws them as the '
    'frames play (Draw over time). Export GIF / MP4, under the image, saves what the view shows.',
)

GROWTH_SAVED = (
    'Saved files',
    'Each save holds a folder for the chosen time reference: Normalized to the selected frame or Normalized to '
    'the germination time. '
    'If plates use different references, every plate is saved under each of them. Each folder '
    'has the per-seedling measurements and the curve and bar chart statistics as CSV files, and a folder of '
    'PNG charts for each measurement: Curve chart for all groups, Curve chart for group … (each seedling of the '
    'group, across plates), and Bar chart for all groups (at 24-hour intervals). Lengths and shoot area also get '
    'the same charts of their growth rate (Growth rate curve chart …, Growth rate bar chart …), with their '
    'statistics in the growth_rate CSV files. '
    'Group names are the names given to the test groups. Session parameters holds the session, the settings '
    'and the optional masks.',
)

CONDITIONS = (
    'Conditions',
    'When groups on different plates share names but differ in treatment, for example the same four genotypes '
    'on one plate per treatment, tick Indicate condition separately from the group name under Select groups. '
    'The setting holds for all three assays and adds a Condition column beside the group names. Click a '
    'group’s Condition to type one or pick one used before in this session, then press Enter. Groups on the '
    'plate without a condition take it too, and new groups take the plate’s condition. Charts of all groups then show a '
    'panel per condition on a shared scale, with each group in the same colour in every panel, and groups are '
    'compared within each condition. The saved CSV files gain a condition column. Combined analysis names such '
    'groups "group · condition", so conditions stay apart unless you rename them. Renaming a group (double-click its '
    'name) or changing its condition keeps the tracking results, also after tracking: the tables, charts and '
    'statistics are drawn again with the new labels, and a plate’s names apply to all three assays.',
)

GROWTH_BARS = (
    'Growth curves and bar charts',
    'Choose what a chart or the Sample list covers in the menu after for: the whole Experiment, one plate, '
    'or one group on a plate. A group shows each seedling as a thin line with the group mean in bold, and its '
    'bars carry a dot per seedling. For length, area and colour, the Curve chart shows group means '
    'with 95% confidence bands when at least three seedlings contribute. Bars show the group mean ± '
    'standard deviation at 24, 48, 72 hours and subsequent available intervals. '
    'Missing observations are left out. Tukey HSD compares groups within each time point. Groups sharing '
    'a letter have no statistically detected difference at that interval. '
    'For lengths and shoot area, tick Growth rate beside the measurement to chart how fast it grows, in mm/h '
    'for roots and mm²/h for shoots. On the Curve chart each seedling’s rate is the slope of its values over '
    '6-hour windows, and groups show the mean of those rates. On the Bar chart each bar is the growth over one '
    '24-hour interval (0–24 h, 24–48 h, …) divided by 24; if a seedling is first measured a few hours into '
    'the interval, its growth is counted from then. Rates can dip below zero where tracing is noisy.',
)


INFO_TOPICS = {
    'About SPIRO Analyzer': (
        ('What SPIRO Analyzer does',
         'Analyze Petri plate time-lapses recorded with SPIRO, the Smart Plate Imaging Robot. '
         'The Analyzer measures germination timing, root length and branching, and projected shoot area and colour. '
         'Use Combined analysis to compare saved results from multiple experiments.'),
        ('From images to results',
         'Open and calibrate the experiment, draw test groups around plants on a plate, and run the assay you need. '
         'Review masks, traces and flagged measurements before using the exported charts and CSV files.'),
        ('Citation',
         'Ohlsson et al. (2024), SPIRO – the automated Petri plate imaging platform designed by biologists, '
         'for biologists. The Plant Journal 118, 584–600. https://doi.org/10.1111/tpj.16587'),
        ('Troubleshooting',
         'Each topic in this tab ends with troubleshooting for its step. In general: check calibration and '
         'drift correction first, as every later measurement depends on them. Try segmentation settings on a '
         'few frames with the preview before running a whole plate, and keep the defaults unless the preview '
         'shows a problem. Check the seedlings in the preview and leave out any that are measured wrongly '
         'before using the charts. Sessions and saved results '
         'store the settings used, so a run can be repeated or reloaded.'),
    ),
    'Image preparation': (
        ('Open the time-lapse',
         'Open an experiment folder or load a saved session. Reopening an experiment brings back its germination '
         'results and, for every plate whose images, groups and settings are unchanged, the root and shoot masks '
         'and charts, so nothing needs tracking again. SPIRO reads plate numbers, timestamps and day or night '
         'labels from SPIRO filenames. Experiment information shows the frame counts for each plate. Edit experiment '
         'start shifts the timestamps in the image filenames and file times by the same amount, preserving the '
         'intervals between images.'),
        ('Calibrate the scale',
         'Detect the scale bar or enter a calibration in pixels per centimetre (px/cm). Divide pixel lengths by '
         'this scale to get centimetres. Divide pixel areas by the scale squared to get square centimetres.'),
        ('Align, crop and save',
         'Drift correction aligns each plate’s frames to a reference. Compare the original and corrected images '
         'side by side, then use the corrected data for analysis if the alignment looks right. Crop the image sets '
         'one area for the whole experiment: drag the frame on the drift-corrected image. Apply shows the previews '
         'cropped, and Edit crop shows the whole frame again. The germination, root '
         'and shoot tabs then open in Cropped view, live charts of all groups show only that area, and saved '
         'image stacks are cropped to it. Cropping changes what is shown and saved, not the measurements, and '
         'the original images are kept. Save stores the session and can export the corrected images, with '
         'optional night greyscale: as TIFF stacks at full resolution and calibrated in cm, or as GIF or MP4 at '
         'reduced size for slides.'),
        ('Troubleshooting',
         'Lengths or areas look too large or too small: check the calibration. If Autodetect scale bar picked '
         'the wrong object, enter the value in Override (px/cm), or align the line with the 1 cm scale bar.\n'
         'Plants jump between frames or traces drift off the roots: run drift correction, compare the two '
         'previews, and turn on Use corrected data for analysis. If the alignment is poor, choose another '
         'Reference frame and run it again.\n'
         'Times are shifted, for example because the SPIRO clock was wrong: use Edit experiment start. It moves '
         'all timestamps by the same amount, so intervals between images stay the same.\n'
         'A plate is missing or has too few frames: check Experiment information. SPIRO reads plates and times '
         'from the filenames, so renamed files may not be found.'),
    ),
    'Seed germination': (
        ('Detect and review seeds',
         'Select a plate, draw and name test groups, and trim the time-lapse if needed. Run Detect seeds and '
         'review their positions and masks in the Plate view. Seeds and seedlings are numbered within each '
         'group in reading order, rows top to bottom and each row left to right; the numbers follow when seeds '
         'are added or removed. Use Segmentation settings to adjust sensitivity, '
         'exclude moisture halos and smooth seed outlines.'),
        CONDITIONS,
        ('How germination is detected',
         'SPIRO compares each seed outline to its early baseline. It looks for a protrusion beyond the original '
         'seed contour that stays in the same direction while the perimeter exceeds the chosen threshold. '
         'Once that pattern persists for the selected number of consecutive frames, SPIRO reports the first '
         'frame in that sequence as the germination time.'),
        ('How to read the results',
         'The germination table reports the confirmed frame and elapsed hours. The curves show the estimated '
         'percentage germinated over time. Seeds without a detected event contribute through their last usable '
         'frame. The seed measurements CSV includes contour area in cm² and perimeter in cm when calibrated. '
         'In the Sample list, clear Include to leave a seed out of the curves, T50 and statistics; the saved '
         'per-seed file keeps it, marked excluded.'),
        ('Live chart',
         'Plays the plate beside the germination curve; the frame slider moves both. Seeds are ringed in red '
         'until they germinate and in green from the germination frame on. Group chooses the seeds, and one group '
         'is shown cropped to it. The chart covers the analysed frames. Style shows the complete curves with a '
         'moving cursor (Cursor) or draws them as the frames play (Draw over time). Nights are shaded grey. '
         'Export GIF / MP4, under the image, saves what the view shows.'),
        ('Final germination',
         'Final germination is the percentage of analyzed seeds that germinated by the end of the time-lapse: '
         'germinated seeds divided by seeds analyzed. It measures how many seeds germinate. The T50 file lists it '
         'for each group with the number of seeds analyzed, germinated and ungerminated. Seeds count as analyzed '
         'when they were tracked and have at least one usable frame.'),
        ('T50 and group comparisons',
         'T50 follows Coolbear et al. (1984): the time until half of the seeds that germinate have germinated. '
         'It measures germination speed apart from how many seeds germinate, so read it together with final '
         'germination. It is taken from the germination curve, where the final level of the curve '
         'stands for the seeds that germinate. If seeds are still germinating when the time-lapse ends, T50 is '
         'underestimated. Groups are compared by resampling their seeds 2,000 times. This gives a 95% confidence '
         'interval for each T50 and a p-value for each pair of groups, adjusted for multiple comparisons (Holm). '
         'Groups sharing a letter have no statistically detected difference. Seeds are treated as independent, so '
         'differences between plates can make p-values too small. The time to 50% of all seeds is listed too, '
         'for studies that use that definition.'),
        ('Troubleshooting',
         'Change Segmentation settings, then check the result in the Plate view before you track. Reset to '
         'defaults restores them, and Load from saved results… reuses the settings of an earlier run.\n'
         'Seeds are missed or their masks are too small: raise Mask sensitivity towards Fainter tissue. Masks '
         'take in agar, dust or neighbours: lower it towards Stricter.\n'
         'Masks include a bright ring of moisture around the seed: raise Ignore moisture halo.\n'
         'Seed outlines are ragged, so noise looks like a protrusion: raise Seed outline smoothing.\n'
         'Germination is called too early (swelling, moving seeds, condensation): raise Consecutive frames to '
         'confirm or Minimum perimeter (× baseline). Called too late or missed for small radicles: lower them.\n'
         'Seeds move or the plate shifts: use drift-corrected data from Image preparation.\n'
         'Seeds outside the test groups are detected, or seeds are missing: redraw the groups so that they '
         'cover only the seeds to analyze. Trim the frame range to leave out frames before sowing or after '
         'the plate was disturbed.\n'
         'Seed numbers change after a seed is added or removed or a group is redrawn: seeds are always '
         'numbered in reading order within their group. Results stay with the seed and the tabs show its '
         'current number; save results again to update saved files.\n'
         'A single seed or frame is wrong: review it in the Plate view and with Save masks for debugging.'),
        ('Further reading',
         'T50: Coolbear, Francis & Grierson (1984), Journal of Experimental Botany 35, 1609–1617. '
         'https://doi.org/10.1093/jxb/35.11.1609\n'
         'Germination curves with censored seeds (Kaplan–Meier): McNair, Sunkara & Frobish (2012), Seed Science '
         'Research 22, 77–95. https://doi.org/10.1017/S0960258511000547\n'
         'Overview of germination measures: Ranal & Santana (2006), Revista Brasileira de Botânica 29(1). '
         'https://doi.org/10.1590/S0100-84042006000100002'),
    ),
    'Root system growth': (
        ('Track roots',
         'Select a plate and frame range and set the test groups. Tracking can use seed positions from the '
         'germination assay or find seedling anchors in the selected groups: each seed, or for seedlings '
         'past germination each stem where it leaves the leaves, also when the leaves of neighbours touch. '
         'Pen marks on the plate are not taken for seedlings.'),
        ('Detect and review seedlings',
         'Where tracking starts on each seedling: the seed, or where the root meets the shoot. Detect seedlings '
         'finds them in the first day frame of the range (night frames show no colour), or takes them over '
         'from the other growth tab when it starts at the same frame. In the Plate view, click a seedling to '
         'remove it and right-click to add one. Reviewed points are kept until you detect again or redraw the '
         'groups. Plates with germination results start from their germination seeds, reviewed in Seed '
         'germination.'),
        ('Segmentation settings (optional)',
         'The defaults suit most plates; change them only when a result looks wrong. Preview segmentation on '
         'the current frame to compare settings such as Local median and Rolling ball, then track again. The '
         'step shows the few settings most images need; the others are in the collapsed Advanced settings '
         'section, which is marked (changed) when any of them differs from its default.'),
        ('How roots are quantified',
         'SPIRO traces the main root from the root/shoot border. In daylight images it follows the stem down '
         'from the leaves and places the border where three cues agree best: the green-yellow hypocotyl turns '
         'into the white root, the stem widens into the hairy collet, and it often bends. The cues are '
         'weighted after borders marked by hand on 160 seedlings from three experiments (mean deviation about '
         '0.4 mm). At night the border stays where it was in the last daylight image. SPIRO uses '
         'connections and previous frames to identify '
         'branches. Each traced centreline is smoothed along its length over about 0.2 mm before it is measured, '
         'so pixel steps and small jitter within the root width do not add length; the preview draws the '
         'smoothed line. SPIRO sums the distance along each centreline in centimetres and reports primary '
         'length, summed lateral length, summed adventitious length, and total length. The total uses the components '
         'you select. With time-lapse constraints enabled, each frame’s trace is used when it runs along the root '
         'traced before; the upper part set by Upper root moved by the shoot (2.5 cm by default) is left out of '
         'that check, as the shoot can push or lift it from the agar. A tip that is too faint to trace in one '
         'frame keeps its earlier trace. Roots slide on the agar as plants grow, so after a gap in imaging the '
         'root may lie up to twice as far from its earlier course and still be followed, and its growth limit '
         'counts from when it was last seen. The root/shoot border is fixed in the tissue and only wobbles as the '
         'crown lifts from the agar: when a daylight trace starts more than 1 mm lower along the root traced '
         'before, and the skipped stretch is covered by the shoot but is not clearly greener than the root '
         'below it, the earlier top is kept (a leaf lying against the upper root). '
         'Laterals emerge from mature tissue, leave the primary towards its tip '
         'or sideways, and grow, so a branch is removed from every frame when it is first seen on the young '
         'part near the primary tip, points back towards the seed, '
         'or grows less than set in Laterals must grow in their first 24 h (0.5 mm by default); these are '
         'background beside the tip, crossing roots of neighbouring seedlings, or stubs. Laterals first seen in '
         'the last 24 h of a run are not judged on growth. The young part is what the primary grew in the 24 h '
         'before, at most No new laterals near the primary tip (10 mm by default): a primary that stopped '
         'growing, as after agravitropic growth, can carry laterals up to its tip. A long root growing down '
         'from the crown beside a primary that grew down is an adventitious root even where it shares the '
         'outline of the primary; a trace that '
         'mostly runs along the shoot is a leaf edge and is not counted, nor is one that leads up or sideways '
         'from the crown rather than down (a leaf or petiole, also at night). Use lateral roots as landmarks for the primary root (Advanced settings, off by default) '
         'keeps the primary trace from running along an established lateral where the two touch. '
         'Thin straight lines that appear across part of one image (camera readout glitches) '
         'are removed before tracing. A root that grows into the plate rim or holder is cut free from it and '
         'still measured. Lateral root count is the number of resolved lateral traces on each seedling. The Curve chart '
         'count curve sums usable seedling counts, while the bar chart shows mean count per seedling.'),
        ('Fill night gaps',
         'Off by default. When a root length could not be measured in night frames, Fill night gaps between '
         'measured frames draws a straight line in time from the measured frame before the gap to the one after '
         'it. Each root category is filled on its own, only when it was measured on both sides, and never '
         'across a day frame or an overlap with another seedling; measured values are never replaced. Filled '
         'values are listed in separate night_filled columns of the measurements CSV, drawn dashed on individual '
         'seedling charts, and included in group means and statistics. Root growth follows a day/night rhythm, '
         'so a filled night shows the average growth over that night, not its course: compare results with and '
         'without filling. Switching it needs no new tracking.'),
        ('Touching seedlings and root crossings',
         'When the leaves or roots of neighbouring seedlings touch, they form one object in the image. SPIRO '
         'divides it between the seedlings, starting from each seedling’s base and its trace in the previous '
         'frame, so each root, including new growth at its tip, is measured on its own. Frames where the object '
         'cannot be divided are marked overlapping_seedlings. '
         'With time-lapse constraints enabled, SPIRO can estimate a missing root length after a detected overlap. '
         'It uses recent growth rates from three reliable observations of each previously tracked root, for up to '
         'two typical frame intervals or four hours, whichever is shorter. The measurements CSV lists estimates '
         'separately, and individual seedling plots show them with a dashed line. Visible laterals and previously '
         'tracked laterals that are hidden at the crossing are reported separately. Group statistics use measured values.'),
        GROWTH_TIME,
        GROWTH_BARS,
        CONDITIONS,
        ('Review and save results',
         'The Sample list shows the seedlings of the experiment, a plate or a group (choose after for) with their '
         'plate, group, condition and number. Clear Include '
         'to leave a seedling out of every measurement, chart and statistic of this tab, for example a plant '
         'that touches the plate edge or another plant. It stays left out until you tick it again. Tracking '
         'saves results for the plates processed so far. Use Save results after editing the time reference or '
         'the seedling selection to update the CSVs and charts.'),
        ('Troubleshooting',
         'Try a change with Apply to current frame on a few typical frames (a day and a night frame, early '
         'and late) before tracking the whole plate. Reset to defaults restores the settings, and Load from '
         'saved results… reuses those of an earlier run. Settings marked Advanced suit standard Arabidopsis '
         'plates; change them for unusual lighting, cameras or roots.\n'
         'Faint or thin roots, root tips or laterals are broken or missing: raise Mask sensitivity towards '
         'Fainter tissue. Agar, scratches or condensation are traced as roots: lower it towards Stricter.\n'
         'Dust and small specks join the traces: raise Remove specks smaller than.\n'
         'Uneven lighting leaves dark or bright patches in the mask: in Advanced settings, try the other '
         'Background method, or change Background scale or Rolling ball radius (smaller follows local '
         'shading, larger only broad shading). Rough mask edges: raise Root edge smoothing.\n'
         'Root length drops or jumps between frames: keep Apply time-lapse constraints on. If a fast-growing '
         'root is cut short, raise Maximum root growth; if a crossing root is added to the tip, lower it.\n'
         'After a gap in imaging the root keeps its earlier length for a few frames: it moved farther than '
         'twice its usual tolerance, and the new trace replaces it after Keep lateral/adventitious roots seen '
         'in frames. Growth over the whole gap is allowed, so no setting needs to change.\n'
         'The upper root moves with the shoot and the trace restarts from the wrong place: raise Upper root '
         'moved by the shoot. New growth of wavy, curling or agravitropic tips is not followed: raise '
         'Growing tip zone, the part near the tip that may change course between frames.\n'
         'The primary root runs into a lateral that lies alongside it: turn on Use lateral roots as landmarks '
         'for the primary root.\n'
         'A leaf droops onto the upper root: check where the trace starts in those frames. A leaf that tints '
         'the root green can move the start below the true root/shoot border, so the primary is too short '
         'from then on; if it stays wrong, leave that seedling out in the Sample list.\n'
         'A seedling marker sits on a scratch, label or the root instead of where the stem leaves the leaves: '
         'the primary starts in the wrong place. Redraw the group so it leaves the object out, or leave that '
         'seedling out in the Sample list.\n'
         'Short false laterals appear and vanish: raise Keep lateral/adventitious roots seen in, or Laterals '
         'must grow in their first 24 h. Background near the primary tip is counted as laterals: raise No new '
         'laterals near the primary tip. Real laterals are removed (short or slow roots, mutants, laterals '
         'close to the tip): lower these settings or set them to Off. A primary that has stopped growing '
         'keeps laterals up to its tip without any change.\n'
         'A root from the crown is counted as adventitious in some frames and lateral in others: it can join '
         'the primary at the crown in one frame and lower down in another. Compare Total root length, which '
         'includes both, or check both columns in the saved measurements.\n'
         'Night frames lack lengths while day frames are fine: turn on Fill night gaps between measured frames '
         'and compare the results with and without it.\n'
         'Total length should leave out a root category: change Include in total and use Recalculate total '
         'length; no new tracking is needed.\n'
         'Two roots lie alongside each other: the shared stretch is given to one seedling, so the other is '
         'too short in those frames. Trim the frame range, or leave one of them out in the Sample list.\n'
         'One seedling is measured wrongly throughout: clear its Include in the Sample list. Trim the frame range '
         'to leave out frames after the roots reach each other.\n'
         'Curves start at different times: change the time reference. Save masks for debugging shows what was '
         'segmented in each frame.'),
        GROWTH_LIVE,
        GROWTH_SAVED,
    ),
    'Shoot system growth': (
        ('Track the whole shoot',
         'Select a plate, frame range and test groups, and review the seedlings as in Root system growth '
         '(Detect and review seedlings). Use the shoot outline in the preview to review segmentation; '
         'Segmentation settings, the last step, are optional. The shoot includes the hypocotyl and ends at the root/shoot border, where the '
         'green-yellow hypocotyl turns into the white root (see Root system growth). '
         'SPIRO counts the pixels in the shoot mask and converts them to projected area in µm². '
         'A change in leaf angle or overlap can change the visible area. Night area estimates can use recent '
         'daylight outlines as a guide.'),
        ('How colour is quantified',
         'Green/red ratio is the mean green intensity divided by the mean red intensity inside the whole shoot '
         'mask. Green/blue ratio divides the same mean green intensity by the mean blue intensity. Both are '
         'measured on daylight frames only. If a 24-hour endpoint falls at night, SPIRO uses the closest '
         'daylight frame and keeps the nominal endpoint label. All curve charts and live charts shade the nights grey, as the legend explains. '
         'Since germination, each seedling has its own time zero, so the shading marks only the hours when every '
         'seedling in the chart was in the dark.'),
        ('How to read the colour ratios',
         'A higher ratio means a greener shoot, for example from more chlorophyll. A lower ratio has several '
         'possible causes, and the two ratios together hint at which one. Chlorosis (yellowing) raises red '
         'relative to green, so green/red falls while green/blue changes little. Anthocyanins absorb green '
         'light, so the shoot turns purple and both ratios fall. Senescence and browning usually lower both '
         'too. These are hints, not proof: pale shoots or background inside the mask can also shift the '
         'ratios. Lighting and camera settings change the values, so compare groups within an experiment '
         'rather than absolute values between SPIROs. Related indices in the literature include NGRDI, '
         '(G − R) / (G + R), which carries the same information as green/red, and the green chromatic '
         'coordinate, G / (R + G + B).'),
        ('Further reading',
         'NGRDI: Tucker (1979), Red and photographic infrared linear combinations for monitoring vegetation. '
         'Remote Sensing of Environment 8, 127–150. https://doi.org/10.1016/0034-4257(79)90013-0\n'
         'Colour indices from RGB images, including chromatic coordinates: Woebbecke et al. (1995), Color indices '
         'for weed identification under various soil, residue, and lighting conditions. Transactions of the '
         'ASAE 38, 259–269. https://doi.org/10.13031/2013.27838'),
        GROWTH_TIME,
        GROWTH_BARS,
        CONDITIONS,
        ('Review and save results',
         'The Sample list shows the seedlings of the experiment, a plate or a group; clear Include to leave a seedling out of every '
         'measurement, chart and statistic of this tab. Results include per-seedling data, group summaries and '
         'the available charts.'),
        ('Troubleshooting',
         'Check a change with Apply to current frame on a day and a night frame before tracking the plate.\n'
         'Pale, yellowing or purple leaves are left out of the shoot: move Green tissue sensitivity towards '
         'Pale or yellowing. Agar, algae or reflections are counted as shoot: move it towards Clearly green.\n'
         'Shoot outlines are too small or too large overall: change Mask sensitivity.\n'
         'Small specks are added to the area: raise Remove specks smaller than.\n'
         'Area jumps when leaves of neighbouring seedlings touch: trim the frame range, or leave those '
         'seedlings out in the Sample list.\n'
         'Colour ratios differ between experiments: compare groups within an experiment, as lighting and '
         'camera settings change the values.\n'
         'Curves start at different times: change the time reference. Save masks for debugging shows what was '
         'segmented in each frame.'),
        GROWTH_LIVE,
        GROWTH_SAVED,
    ),
    'Combined analysis': (
        ('Choose results and groups',
         'Select the assay and add experiments with saved results. Choose a results folder for each experiment '
         'and review which plates and groups to include. Giving groups the same combined name pools them for '
         'comparison. For growth, choose a common time reference and optionally limit the analysis to the '
         'shortest time-lapse.'),
        ('How groups are compared',
         'Growth comparisons use either individual seedlings or plate averages at each time point. Choose the '
         'unit that received the treatment. If the treatment was applied to whole plates, seedlings within each '
         'plate are subsamples. Germination uses the same T50 as the germination tab (Coolbear et al. 1984: '
         'the time to half of the seeds that germinate), with its 95% confidence interval and the resampling '
         'comparison of groups; it always resamples seeds. The plate-average choice applies to the germination '
         'time bar chart. Each group can also be shown per experiment, to spot differences between SPIROs.'),
        ('Time axis',
         'For roots and shoots, choose the time reference the experiments were saved with. Saves hold only the '
         'reference chosen in the root or shoot tab, so the tab switches to the other one when no experiment '
         'has the current one. Experiments saved with a different reference are left out, with a warning.'),
        ('Save and repeat a comparison',
         'Save combined results exports data, statistics, charts as PNG and PDF, and a summary. Files and charts '
         'are named as in the germination, root and shoot tabs, with by experiment added to the per-group '
         'charts. The saved recipe records the input results and group selections so you can reopen the same '
         'comparison.'),
        ('Troubleshooting',
         'An experiment is missing from the list of results: save its results in the germination, root or '
         'shoot tab first, then add it with Add experiment…. Use results from picks an earlier save; the newest '
         'is used otherwise.\n'
         'An experiment is left out with a warning: it was saved with another time reference. Change Time '
         'measured from, or save it again with the matching reference in the root or shoot tab.\n'
         'The same treatment appears as separate groups: give the groups the same combined name with Rename…. '
         'Use Exclude for plates or groups that should not be compared.\n'
         'Groups appear as "group · condition": the experiment was saved with conditions kept apart from group '
         'names, so conditions are not pooled. Rename them to pool them.\n'
         'Curves end at different times: turn on Limit to the shortest time-lapse.\n'
         'p-values look too small when whole plates were treated: compare using Plate averages.\n'
         'Change the order and colours of groups in Chart order and colours. Load recipe… reopens a saved '
         'comparison.'),
    ),
}
