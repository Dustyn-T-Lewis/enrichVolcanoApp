# enrichVolcanoApp 0.2.2

* Needs enrichVolcano 3.2.0, whose dot matrix colours each contrast's name and
  group box, and whose errors name the function that was called.

# enrichVolcanoApp 0.2.1

* Needs enrichVolcano 3.1.0, for its new dot matrix: tinted row groups, names
  on the left, and keys beside the count bars.

# enrichVolcanoApp 0.2.0

* Works with enrichVolcano 3.0, and needs 3.0.1 or later. The app had been written for
  0.3.0 and no longer started against anything newer.
* Three plots, one tab each: the volcano ring, the contrast scatter and the dot
  matrix.
* The package now reads limma, limpa, proteoDA, MSstats and fgsea tables as
  they are, so the column boxes are optional and folded away.
* A table the package cannot read shows its message in the plot panel.
* Downloads go through `enrichVolcano::write_plot()`: PDF with embedded fonts.
  The PNG download is gone.
