Now that our dataset is ready, let's run some analyses. The main goal of the original study where this data came from was to examine the environmental drivers of nodulation, i.e., if the appearance of nodulation was related to changes in environmental conditions. We will see some of the methods that can be used to investigate these questions.

## Violin plots

The first thing we will do is plot a simple violin plot to see if there are differences between the environmental conditions that nodulators inhabit. We will use basic `ggplot` functions with the values stored in the `combined.fixed` object, and save the results as pdf.

```
pdf(file="BIO1.vs.nodulation.pdf", width = 6, height = 6)
ggplot(combined.fixed, aes(x = nodulation, y = BIO1, fill = nodulation)) + 
  geom_violin(trim = FALSE) + ylim(min(0), (max(300)))
dev.off()

pdf(file="elevation.vs.nodulation.pdf", width = 6, height = 6)
ggplot(combined.fixed, aes(x = nodulation, y = elevation, fill = nodulation)) + 
  geom_violin(trim = FALSE) + ylim(min(combined.fixed$elevation), (max(combined.fixed$elevation)))
dev.off()
```
Your plots should look like this:
[BIO1.vs.nodulation.pdf](https://github.com/carol-siniscalchi/BiodiversityDataWrangling/files/9537779/BIO1.vs.nodulation.pdf)

