Some breast cancers almost vanish with the chemo given before surgery. Others barely change. I wanted to know if a tumour's genes could tell the two apart before treatment even starts.

So I built Genesis, an open-source test that reads the gene expression of one biopsy and estimates the chance that some cancer will still be there after chemo.

What's in it:
• 4,305 patients from 24 public GEO datasets, measured on 8 different platforms
• A gene co-expression network (WGCNA) that groups genes which rise and fall together
• A machine learning model that scores one patient at a time, checked by leaving out each dataset in turn
• A web app that shows what pushed each score up or down, and refuses to answer when a sample looks wrong

Before the final test, I locked the model and wrote down what would count as a pass. Then I ran it once on 141 patients it had never seen. It ranked them better than chance (AUROC 0.67), but it missed the stricter target I had set. 141 patients turned out to be too few to settle it. A proper check needs about 400.

I've written all of it up, including the part that failed.

Preprint (medRxiv, not yet peer reviewed): [medRxiv link]
Code and data: https://github.com/chingkheinganba231005/Gene-Co-expression-test-for-BreastCancer
Try the app: https://chingkheinganba231005.github.io/Gene-Co-expression-test-for-BreastCancer/

Research use only. It is not a medical device and should not be used for treatment decisions. I used an AI coding assistant during the project, and the paper describes how.

If you work in oncology, bioinformatics or ML, I'd really like your feedback.

#BreastCancer #Bioinformatics #MachineLearning #OpenScience #CancerResearch
