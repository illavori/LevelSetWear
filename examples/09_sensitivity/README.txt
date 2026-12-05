LevelSetWear, example 09: sensitivity to the numerical parameters
(Sections 5.2 to 5.4, Tables 6 and 7 and Fig. 22 of the article)

The runs of the sensitivity studies, each one changing one parameter of the run of
the article around its values (gross slip: example 05, elements of 10 um, 4x4 points,
level set grid le/16, cycle jump 100, kernel radius le; partial slip: example 08,
elastic-plastic, cycle jump 3000). With the element size le the grid spacing and the
kernel radius change in proportion.

  test          case          model        changes
  gross_slip    SENS_le20     level set    elements of 20 um
  gross_slip    SENS_le5      level set    elements of 5 um
  gross_slip    SENS_p2       level set    2x2 integration points
  gross_slip    SENS_p8       level set    8x8 integration points
  gross_slip    SENS_dx8      level set    level set grid le/8
  gross_slip    SENS_dx32b    level set    level set grid le/32, narrow band 3.75 um as the base run
  gross_slip    SENS_dN50     level set    cycle jump 50
  gross_slip    SENS_dN200    level set    cycle jump 200
  gross_slip    SENS_r05      level set    kernel radius 0.5 le
  gross_slip    SENS_r2       level set    kernel radius 2 le
  partial_slip  TSENS_le20    level set    elements of 20 um
  partial_slip  TSENS_le12p5  level set    elements of 12.5 um
  partial_slip  TSENS_le8     level set    elements of 8 um
  partial_slip  TSENS_le5     level set    elements of 5 um
  partial_slip  TOBLS_P2      level set    2x2 integration points
  partial_slip  TSENS_p8      level set    8x8 integration points
  partial_slip  TSENS_dx8     level set    level set grid le/8
  partial_slip  TSENS_dx32    level set    level set grid le/32
  partial_slip  TSENS_dN1500  level set    cycle jump 1500
  partial_slip  TSENS_dN6000  level set    cycle jump 6000
  partial_slip  TSENS_r05     level set    kernel radius 0.5 le
  partial_slip  TSENS_r2      level set    kernel radius 2 le
  gross_slip    MCK_le20      mesh motion  elements of 20 um
  gross_slip    MCK_le12p5    mesh motion  elements of 12.5 um
  gross_slip    MCK_le8       mesh motion  elements of 8 um
  gross_slip    MCK_le5       mesh motion  elements of 5 um
  partial_slip  TOB_P_le20    mesh motion  elements of 20 um
  partial_slip  TOB_P_le12p5  mesh motion  elements of 12.5 um
  partial_slip  TOB_P_le8     mesh motion  elements of 8 um
  partial_slip  TOB_P_le5     mesh motion  elements of 5 um
  partial_slip  TOB_P_dN1500  mesh motion  cycle jump 1500
  partial_slip  TOB_P_dN6000  mesh motion  cycle jump 6000

Every case has its run.bat. The level set runs use src/uelWearLS.for. The mesh-motion
runs ship only inputData.py, and run.bat copies the scripts of example 08 and
src/umeshArchard2D.for next to it. Their results are read as in examples 05 and 08
(extractMcColl.py, extractTobi.py and the wearOnly approach of extractTobi.py), and the
Newton iterations of every run are in figures/fig22_iterations/runs_*.csv.
The runs are long, from about 1 h (elements of 20 um) to 23 h (elements of 5 um) of
CPU time each.
