import re
T="/home/imalsky/tmp/claude-7011/-home-imalsky-VULCAN-Project/20c05fdd-7ab8-5de7-9745-29dcb471898a/scratchpad/papers/soss/txt/"
n=lambda s: re.sub(r"[\s\-‐“”\"'’]+","",s).lower()
Q=[("w96_radica26","separate pre- and post-step background scaling"),("w96_wang26","fit the background model to the flux level at y ∈ [200, 250] on either side of the flux jump (x ≃ 700)"),("w107_krish26","independently scaling the STScI SOSS background model either side of the background step"),
("w107_murphy25","We subtract the background by scaling the standard STScI background model independently on either side of the background step"),("gj357b_taylor25","we do not find that it is necessary to independently scale the background model before and after the background"),
("t1c_radica25","a single scaling for the whole detector did"),("hp18_fournier24","did not perfectly remove the background step"),("w52_fournier25","does not completely remove the background"),("w17_louie25","On the right side of the break, we use x ∈ [750,850], y ∈ [210,250]"),
("hp12_heinke26","The default ExoTEDRF method applied in the standard reduction determines the scaling factor using a single rectangular low-flux region"),("w69_wang26","The subsequent 1/f correction removed the remaining background as well as the correlated noise"),("t1b_lim23","we split the background model into two separate sections along the line tracing the jump in background flux and fitted their amplitude separately"),
("w166_mayo25","the computed background scaling factor was 0.76582"),("w39_feinstein23","calculated here to be 0.881"),("k218_schmidt25","pre- and post-step scaling factor of 0.95784 and 0.92449"),("toi270_benneke24","pre- and post-step scaling values of 0.44652 and 0.46411")]
for f,q in Q:
    t=n(open(T+f+".txt",errors="ignore").read()); print("OK " if n(q) in t else "NO ", f, "|", q[:80])
