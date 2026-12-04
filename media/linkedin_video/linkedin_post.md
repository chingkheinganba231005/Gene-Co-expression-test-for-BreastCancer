I've put my breast cancer project up as a preprint, and I made a short video about it.

Many patients with breast cancer get chemotherapy before surgery. In some of them the tumour is gone by the time of the operation, and in others a lot of it is still there. I wanted to see whether the gene expression of the first biopsy could predict which way it would go.

I used public data from 4,305 patients in 24 studies on GEO. I grouped genes into co-expression modules with WGCNA, built a logistic regression model from four gene scores, and checked it by leaving out one study at a time. I also made a small web app called Genesis. It runs in the browser, shows the score and what moved it, and won't give a score if a sample looks too different from the training data.

Before the final test I froze the model and wrote down what would count as a pass. I then tested it once on 141 new patients. It did better than chance (AUROC 0.67) but didn't reach the target I had set, and the test was too small to say much more. A proper check would need about 400 patients.

Preprint (not peer reviewed yet): [medRxiv link]
Code and data: https://github.com/chingkheinganba231005/Gene-Co-expression-test-for-BreastCancer
App: https://chingkheinganba231005.github.io/Gene-Co-expression-test-for-BreastCancer/

This is for research only and isn't a medical device. I used an AI coding assistant during the project, and the paper describes how.

If you work in oncology, bioinformatics or machine learning, I'd be glad to hear what you think.

#BreastCancer #Bioinformatics #OpenScience
