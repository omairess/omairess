grp_setup_inputs<-function(session)session$setInputs(
  t0_clock=8,duration=36,dated=FALSE,start_iso="",input_mode="manual",auto_recalc=FALSE,
  model_version="2024fe",custom_params=FALSE,baseline_on=22,baseline_off=8,dt_choice="1",
  w1=.35,w2=.4,pvt_ceiling=20,index_threshold=.66,prediction_scale="raw",state_metric="PVT",state_variable="u",
  kss_decimal=".",vas_decimal=".",pvt_decimal=".",vas_min=0,vas_max=100,vas_direction="direct",
  kss_show_mean=TRUE,vas_show_mean=TRUE,pvt_show_mean=TRUE,pvt_lapse_rule=">=500 ms")
# Seven participants, unequal subgroup sizes, one participant without an AGE label.
grp_file<-function() {
  f<-tempfile(fileext=".csv")
  writeLines(c("ID,SEX,AGE,KSS_10h,KSS_14h,KSS_18h,KSS_22h",
    "s1,F,young,2,3,5,7","s2,F,young,3,3,6,8","s3,F,old,2,2,4,6","s4,M,young,4,5,6,8",
    "s5,M,old,3,4,4,5","s6,M,old,1,2,3,6","s7,M,,5,5,7,9"),f)
  f
}
grp_upload<-function(session,f,groups) {
  session$setInputs(kss_file=data.frame(name=basename(f),size=file.info(f)$size,type="text/csv",datapath=f),
    kss_cols_selected=c("KSS_10h","KSS_14h","KSS_18h","KSS_22h"),kss_id_col="ID",kss_group_col=groups)
}
box_value<-function(x)as.numeric(sub(".*<h3>([^<]+)</h3>.*","\\1",x$html))

testthat::test_that("fr_combine_groups builds subgroup combinations and leaves single variables untouched", {
  raw<-data.frame(ID=1:5,SEX=c("F","F","M","M","M"),AGE=c("y","o","y"," ",NA),K1=1:5,stringsAsFactors=FALSE)
  none<-fr_combine_groups(raw,c("__none__",""))
  testthat::expect_identical(none$group,"__none__");testthat::expect_identical(none$data,raw)
  one<-fr_combine_groups(raw,"SEX",columns="K1")
  testthat::expect_identical(one$group,"SEX");testthat::expect_identical(one$data,raw)
  two<-fr_combine_groups(raw,c("SEX","AGE"),columns="K1")
  testthat::expect_identical(two$vars,c("SEX","AGE"))
  testthat::expect_identical(two$data[[two$group]],c("F & y","F & o","M & y",NA,NA))
  testthat::expect_false(two$group%in%names(raw))
  testthat::expect_identical(names(two$data)[1:4],names(raw))
  testthat::expect_error(fr_combine_groups(raw,c("SEX","nope")),"not found")
  testthat::expect_error(fr_combine_groups(raw,c("SEX","K1"),columns="K1"),"measurement column")
  # A raw column that already carries the combined name is never overwritten.
  raw2<-raw;raw2[["SEX & AGE"]]<-"keep"
  three<-fr_combine_groups(raw2,c("SEX","AGE"))
  testthat::expect_identical(raw2[["SEX & AGE"]],three$data[["SEX & AGE"]])
  testthat::expect_false(identical(three$group,"SEX & AGE"))
})

testthat::test_that("group styles follow the DANCE palette, keyed by group name", {
  g<-c("d","b","a","c")
  s<-fr_group_styles(g,BIOMAS_COL$vas,"triangle-up")
  testthat::expect_identical(names(s$colour),g)
  # Sorted reference: a, b, c, d take the four medium hues in order.
  testthat::expect_identical(unname(s$colour[c("a","b","c","d")]),c("#00b0be","#f45f74","#98c127","#ffb255"))
  testthat::expect_identical(unname(s$dash[c("a","b","c","d")]),c("solid","dash","dot","dashdot"))
  testthat::expect_true(all(s$symbol=="triangle-up"))          # marker shape = outcome
  # Colour follows the name: a subset keeps the colours it had in the full set.
  sub<-fr_group_styles(c("c","a"),BIOMAS_COL$kss,"circle",all_levels=g)
  testthat::expect_identical(sub$colour[["c"]],s$colour[["c"]]);testthat::expect_identical(sub$dash[["a"]],"solid")
  only<-fr_group_styles("c",BIOMAS_COL$kss,"circle",all_levels=g)
  testthat::expect_identical(only$colour[["c"]],"#98c127")
  # One series: the outcome's own colour, marker and dash.
  one<-fr_group_styles("All",BIOMAS_COL$pvt,"square","solid")
  testthat::expect_identical(unname(one$colour),"#98c127")
  testthat::expect_identical(unname(one$symbol),"square");testthat::expect_identical(unname(one$dash),"solid")
  comb<-fr_group_styles("Selected groups combined",BIOMAS_COL$kss,"circle",all_levels=g)
  testthat::expect_identical(unname(comb$colour),"#00b0be")
  # Past four hues the light partners appear; past eight the open marker.
  many<-fr_group_styles(sprintf("g%02d",1:10),NULL,"circle")
  testthat::expect_identical(unname(many$colour[5:8]),c("#8fd7d7","#ff8ca1","#bdd373","#ffcd8e"))
  testthat::expect_identical(unname(many$symbol[9:10]),c("circle-open","circle-open"))
  testthat::expect_identical(group_colours("All"),c(All="#00b0be"))
})

testthat::test_that("combined group statistics reproduce the ungrouped analysis exactly", {
  f<-grp_file()
  shiny::testServer(server,{
    grp_setup_inputs(session)
    grp_upload(session,f,"__none__")
    session$setInputs(btn_run=1)
    z0<-valid_bundle()$results$comparisons$KSS
    ref<-lapply(c(r="kss_vb_r",ccc="kss_vb_ccc",rmse="kss_vb_rmse",mae="kss_vb_mae",bias="kss_vb_bias",
      ind="kss_vb_ccc_ind",subj="kss_vb_ccc_subj"),function(o)box_value(output[[o]]))
    # Drop the participant without an AGE label from the reference, because a
    # combined SEX x AGE group cannot hold that participant either.
    session$setInputs(kss_subjects_selected=paste0("s",1:6),btn_run=2)
    ref6<-lapply(c(r="kss_vb_r",ccc="kss_vb_ccc",rmse="kss_vb_rmse",mae="kss_vb_mae",bias="kss_vb_bias",
      ind="kss_vb_ccc_ind",subj="kss_vb_ccc_subj"),function(o)box_value(output[[o]]))
    testthat::expect_false(isTRUE(all.equal(ref,ref6)))

    grp_upload(session,f,c("SEX","AGE"))
    r<-imported$KSS()
    testthat::expect_identical(r$settings$group_vars,c("SEX","AGE"))
    testthat::expect_setequal(unique(r$observations$group),c("F & young","F & old","M & young","M & old"))
    testthat::expect_false("s7"%in%r$observations$subject)
    session$setInputs(kss_subjects_selected=NULL,btn_run=3)
    z<-valid_bundle()$results$comparisons$KSS
    testthat::expect_equal(nrow(z$cells),16)
    cells<-lapply(c(r="kss_vb_r",ccc="kss_vb_ccc",rmse="kss_vb_rmse",ind="kss_vb_ccc_ind",subj="kss_vb_ccc_subj"),
      function(o)box_value(output[[o]]))
    # Group-by-time cells differ from the total-sample means ...
    testthat::expect_false(isTRUE(all.equal(cells$r,ref6$r)))
    testthat::expect_false(isTRUE(all.equal(cells$rmse,ref6$rmse)))
    # ... whereas the individual-level statistics use the same observations.
    testthat::expect_equal(cells$ind,ref6$ind)
    testthat::expect_equal(cells$subj,ref6$subj)
    testthat::expect_match(output$kss_ui_groups$html,"kss_stat_unit",fixed=TRUE)
    testthat::expect_match(output$kss_ui_groups$html,"fr_info_open",fixed=TRUE)
    testthat::expect_match(output$kss_exclusions,"16 group/time-point means",fixed=TRUE)

    session$setInputs(kss_stat_unit="combined")
    comb<-lapply(c(r="kss_vb_r",ccc="kss_vb_ccc",rmse="kss_vb_rmse",mae="kss_vb_mae",bias="kss_vb_bias",
      ind="kss_vb_ccc_ind",subj="kss_vb_ccc_subj"),function(o)box_value(output[[o]]))
    testthat::expect_equal(comb,ref6)
    testthat::expect_match(output$kss_exclusions,"4 time-point means over the selected groups combined",fixed=TRUE)
    cc<-fr_combined_cells(z)
    session$setInputs(kss_subjects_selected=paste0("s",1:6),kss_group_col="__none__",btn_run=4)
    z6<-valid_bundle()$results$comparisons$KSS
    testthat::expect_equal(cc$observed,z6$cells$observed)
    testthat::expect_equal(cc$n,z6$cells$n)
    testthat::expect_equal(cc$pred_raw,z6$cells$pred_raw)
    testthat::expect_equal(cc$residual_bounded,z6$cells$residual_bounded)
    testthat::expect_identical(names(cc),names(z6$cells))
  })
})

testthat::test_that("deselected groups and a single remaining group behave as before", {
  f<-grp_file()
  shiny::testServer(server,{
    grp_setup_inputs(session)
    grp_upload(session,f,"SEX")
    session$setInputs(kss_stat_unit="combined",kss_groups_selected="F",btn_run=1)
    z<-valid_bundle()$results$comparisons$KSS
    cc<-fr_combined_cells(z)
    testthat::expect_equal(cc$observed,z$cells$observed)
    testthat::expect_equal(cc$n,c(3,3,3,3))
    testthat::expect_true(all(cc$group=="Selected groups combined"))
  })
})

testthat::test_that("Results plots give groups distinct styles and no graph says unvalidated", {
  f<-grp_file()
  shiny::testServer(server,{
    grp_setup_inputs(session)
    grp_upload(session,f,c("SEX","AGE"))
    session$setInputs(kss_show_indiv=TRUE,btn_run=1)
    js<-paste(as.character(output$plt_kss_pvt),collapse="")
    for(col in c("#00b0be","#f45f74","#98c127","#ffb255","#5e86a3"))testthat::expect_match(js,col,fixed=TRUE)
    testthat::expect_identical(BIOMAS_COL$model,"#5e86a3")   # Farrow & Ball Belvedere Blue (approx.)
    for(dash in c("\"dash\"","\"dot\"","\"dashdot\""))testthat::expect_match(js,dash,fixed=TRUE)
    for(old in c("#1a3a6b","#33322e","#e74c3c","#e67e22","#8e44ad","#2980b9","#c0392b"))testthat::expect_false(grepl(old,js,fixed=TRUE),info=old)
    testthat::expect_match(js,"KSS observed: F & old (mean +/- SD)",fixed=TRUE)
    testthat::expect_false(grepl("unvalidated",js,ignore.case=TRUE))
    session$setInputs(risk_overlay_sleep=TRUE,risk_overlay_scale="risk")
    jr<-paste(as.character(output$plt_risk),collapse="")
    testthat::expect_false(grepl("unvalidated",jr,ignore.case=TRUE))
    testthat::expect_match(jr,"Illustrative threshold",fixed=TRUE)
    testthat::expect_match(jr,"#5e86a3",fixed=TRUE)
    jk<-paste(as.character(output$kss_plt_ts),collapse="")
    testthat::expect_false(grepl("unvalidated",jk,ignore.case=TRUE))
  })
})

testthat::test_that("every information popup has a formula-bearing body and resolvable references", {
  keys<-c("stat_unit","rmse","mae","bias","pearson","ccc_group","ccc_ind","ccc_subj","cross_ccc","calib","sim_spacing","sim_scale","group_fit")
  testthat::expect_true(all(keys%in%names(FR_INFO)))
  for(k in names(FR_INFO)){
    e<-FR_INFO[[k]]
    testthat::expect_true(all(c("title","plain","body","refs")%in%names(e)),info=k)
    testthat::expect_true(length(e$refs)>=1&&all(e$refs%in%names(FR_REF)),info=k)
    html<-as.character(fr_info_modal(k))
    testthat::expect_match(html,e$title,fixed=TRUE,info=k)
    testthat::expect_match(html,"References",fixed=TRUE,info=k)
    testthat::expect_match(html,"MathJax",fixed=TRUE,info=k)
    testthat::expect_match(as.character(fr_info_button(k)),paste0("fr_info_open(&#39;|'),(&#39;|')",k,"(&#39;|')"),info=k)
  }
  for(k in setdiff(keys,c("calib","sim_spacing","cross_ccc")))
    {b<-paste(as.character(FR_INFO[[k]]$body),collapse="");testthat::expect_true(grepl("\\(",b,fixed=TRUE)||grepl("$$",b,fixed=TRUE),info=k)}
  testthat::expect_null(fr_info_modal("no_such_key"))
  testthat::expect_true(all(grepl("doi:10\\.[0-9]{4,}/",unlist(FR_REF))))
  ui_html<-as.character(ui)
  for(k in c("rmse","mae","bias","pearson","ccc_group","ccc_ind","ccc_subj","sim_spacing","sim_scale","calib"))
    testthat::expect_match(ui_html,paste0("fr_info_open(&#39;|'),(&#39;|')",k,"(&#39;|')"),info=k)
  shiny::testServer(server,{
    testthat::expect_error(session$setInputs(fr_info_open="ccc_ind"),NA)
    testthat::expect_error(session$setInputs(fr_info_open="no_such_key"),NA)
  })
})

gf_boxes<-function(output,prefix="kss")vapply(c(rmse="_vb_rmse",mae="_vb_mae",bias="_vb_bias",r="_vb_r",
  ccc_group="_vb_ccc",ccc_ind="_vb_ccc_ind",ccc_subj="_vb_ccc_subj"),function(o)box_value(output[[paste0(prefix,o)]]),1)

testthat::test_that("fit per subgroup matches the value boxes and the tests are reproducible", {
  f<-grp_file()
  shiny::testServer(server,{
    grp_setup_inputs(session)
    grp_upload(session,f,"SEX")
    session$setInputs(btn_run=1)
    z<-valid_bundle()$results$comparisons$KSS
    if(exists(".Random.seed",envir=globalenv()))rm(".Random.seed",envir=globalenv())
    set.seed(7);before<-.Random.seed
    g<-fr_group_fit(z,"raw",B_perm=199,B_boot=99)
    testthat::expect_identical(.Random.seed,before)
    testthat::expect_identical(fr_group_fit(z,"raw",B_perm=199,B_boot=99),g)
    testthat::expect_identical(g$fit$group,c("F","M","Total (selected groups combined)"))
    testthat::expect_equal(g$fit$participants,c(3,4,7))
    testthat::expect_equal(g$fit$observations,c(12,16,28))
    # Total row = value boxes with the groups combined (displayed precision).
    session$setInputs(kss_stat_unit="combined")
    tot<-gf_boxes(output);row<-unlist(g$fit[3,names(tot)])
    testthat::expect_equal(unname(round(row,c(2,2,2,3,3,3,3))),unname(tot))
    # Group rows = value boxes with only that group selected.
    for(k in 1:2){
      session$setInputs(kss_stat_unit="cells",kss_groups_selected=g$fit$group[k],btn_run=1+k)
      b<-gf_boxes(output);row<-unlist(g$fit[k,names(b)])
      testthat::expect_equal(unname(round(row,c(2,2,2,3,3,3,3))),unname(b),info=g$fit$group[k])
    }
    # Kruskal-Wallis rows equal a direct computation on per-participant values.
    kept<-z$observations[z$observations$exclusion=="",]
    pred<-z$cells$pred_raw[match(kept$time_h,z$cells$time_h)]
    bias<-tapply(pred-kept$value,kept$subject,mean);grp<-tapply(kept$group,kept$subject,`[`,1)
    kt<-kruskal.test(as.numeric(bias),factor(grp))
    row<-g$tests[g$tests$measure=="Bias (model - observed) per participant",]
    testthat::expect_equal(row$p,kt$p.value);testthat::expect_equal(row$df,1)
    testthat::expect_equal(nrow(g$tests),10)
    testthat::expect_equal(g$tests$p_holm,p.adjust(g$tests$p,"holm"))
    testthat::expect_equal(g$tests$p_bonferroni,pmin(1,10*g$tests$p))
    testthat::expect_true(all(g$tests$p_holm>=g$tests$p&g$tests$p_bonferroni>=g$tests$p_holm))
    pp<-g$tests$p[g$tests$compared_as=="Group-level value"]
    testthat::expect_true(all(pp>=1/200&pp<=1))
    testthat::expect_true(all(c("ccc_group_lo","ccc_group_hi","ccc_ind_lo","ccc_ind_hi")%in%names(g$fit)))
    # Three participants per group: intervals computed; fewer than three: not.
    testthat::expect_true(all(is.finite(g$fit$ccc_ind_lo)&g$fit$ccc_ind_lo<=g$fit$ccc_ind&g$fit$ccc_ind<=g$fit$ccc_ind_hi))
  })
})

testthat::test_that("subgroup fit handles one group, within-subject groups and a null permutation", {
  obs<-data.frame(group=rep(c("A","B"),each=8),subject=rep(paste0("s",1:4),each=4),time_h=rep(1:4,4),
    occasion=rep(paste0("t",1:4),4),value=c(3,4,5,6,2,4,4,7,3,3,5,6,2,5,5,6),exclusion="",stringsAsFactors=FALSE)
  cells<-data.frame(group="A",time_h=1:4,pred_raw=c(3,4,5,6),pred_bounded=c(3,4,5,6))
  one<-fr_group_fit(list(observations=obs[obs$group=="A",],cells=cells),B_perm=99,B_boot=99)
  testthat::expect_equal(nrow(one$tests),0);testthat::expect_match(one$notes,"Only one group")
  testthat::expect_equal(nrow(one$fit),2)
  mixed<-obs;mixed$group[c(1,2)]<-"B"
  w<-fr_group_fit(list(observations=mixed,cells=cells),B_perm=99,B_boot=99)
  testthat::expect_equal(nrow(w$tests),0);testthat::expect_match(w$notes,"more than one group")
  two<-fr_group_fit(list(observations=obs,cells=cells),B_perm=99,B_boot=99)
  testthat::expect_true(all(is.na(two$fit$ccc_ind_lo)))   # 2 participants per group: no bootstrap interval
  testthat::expect_true(all(two$tests$p[is.finite(two$tests$p)]>0))
  testthat::expect_error(fr_group_fit(list(observations=transform(obs,exclusion="x"),cells=cells)),"No kept")
})

testthat::test_that("the subgroup popup opens, renders three tables and downloads a CSV", {
  f<-grp_file()
  shiny::testServer(server,{
    grp_setup_inputs(session)
    grp_upload(session,f,c("SEX","AGE"))
    session$setInputs(btn_run=1)
    testthat::expect_match(output$kss_ui_groups$html,"kss_btn_groupfit",fixed=TRUE)
    session$setInputs(kss_btn_groupfit=1)
    fit<-output$kss_gf_fit;part<-output$kss_gf_part;tst<-output$kss_gf_tests
    testthat::expect_match(fit,"Total (selected groups combined)",fixed=TRUE)
    testthat::expect_match(fit,"F &amp; young",fixed=TRUE)
    testthat::expect_match(part,"median|\\[",perl=TRUE)
    testthat::expect_match(tst,"Kruskal-Wallis",fixed=TRUE)
    testthat::expect_match(tst,"Permutation",fixed=TRUE)
    testthat::expect_match(tst,"p (Holm)",fixed=TRUE)
    testthat::expect_match(tst,"p (Bonferroni)",fixed=TRUE)
    csv<-readLines(output$kss_gf_csv)
    testthat::expect_match(csv[1],"BioMas 1.3.12",fixed=TRUE)
    testthat::expect_true(any(grepl("^# table 3: tests",csv)))
    testthat::expect_true(any(grepl("Kruskal-Wallis",csv)))
    testthat::expect_true(any(grepl("p_holm",csv,fixed=TRUE)&grepl("p_bonferroni",csv,fixed=TRUE)))
  })
})

testthat::test_that("pairwise comparisons: Dunn test, pairwise permutations and per-measure adjustment", {
  f<-grp_file()
  shiny::testServer(server,{
    grp_setup_inputs(session)
    grp_upload(session,f,"SEX")
    session$setInputs(btn_run=1)
    g2<-fr_group_fit(valid_bundle()$results$comparisons$KSS,B_perm=99,B_boot=99)
    testthat::expect_equal(nrow(g2$pairwise),0)
    testthat::expect_true(any(grepl("already the pairwise comparison",g2$notes)))
    grp_upload(session,f,c("SEX","AGE"))
    session$setInputs(btn_run=2)
    z<-valid_bundle()$results$comparisons$KSS
    g<-fr_group_fit(z,B_perm=199,B_boot=99)
    w<-g$pairwise
    testthat::expect_equal(nrow(w),6*10)            # 4 groups -> 6 pairs, 10 measures
    testthat::expect_true(all(w$group_a<w$group_b))
    # Group-level differences equal the differences of the table-1 rows.
    lab<-c(RMSE="rmse",MAE="mae","Bias (model - observed)"="bias","Pearson r"="r",
      "CCC (group mean curve)"="ccc_group","CCC (individual ratings)"="ccc_ind")
    for(m in names(lab)){
      x<-w[w$measure==m,]
      a<-g$fit[[lab[[m]]]][match(x$group_a,g$fit$group)];b<-g$fit[[lab[[m]]]][match(x$group_b,g$fit$group)]
      testthat::expect_equal(x$difference,a-b,tolerance=1e-10,info=m)
      testthat::expect_true(all(x$p>=1/200&x$p<=1),info=m)
    }
    # Holm and Bonferroni within each measure across its 6 pairs.
    for(m in unique(w$measure)){
      x<-w[w$measure==m,]
      testthat::expect_equal(x$p_holm,p.adjust(x$p,"holm"),info=m)
      testthat::expect_equal(x$p_bonferroni,p.adjust(x$p,"bonferroni"),info=m)
    }
    # Dunn's test equals an independent implementation (rstatix, when installed).
    kept<-z$observations[z$observations$exclusion=="",]
    pred<-z$cells$pred_raw[match(kept$time_h,z$cells$time_h)]
    pp<-data.frame(bias=as.numeric(tapply(pred-kept$value,kept$subject,mean)),
      group=as.character(tapply(kept$group,kept$subject,`[`,1)))
    x<-w[w$measure=="Bias (model - observed) per participant",]
    if(requireNamespace("rstatix",quietly=TRUE)){
      r<-as.data.frame(rstatix::dunn_test(pp,bias~group,p.adjust.method="holm"))
      k<-match(paste(x$group_a,x$group_b),paste(r$group1,r$group2))
      testthat::expect_false(anyNA(k))
      testthat::expect_equal(x$p,r$p[k],tolerance=1e-10)
      testthat::expect_equal(x$p_holm,r$p.adj[k],tolerance=1e-10)
    }
    med<-tapply(pp$bias,pp$group,median)
    testthat::expect_equal(x$difference,as.numeric(med[x$group_a]-med[x$group_b]))
    # Popup: table 4 with its measure filter, and the CSV section.
    session$setInputs(kss_btn_groupfit=1)
    testthat::expect_match(output$kss_gf_pairs,"Dunn test",fixed=TRUE)
    session$setInputs(kss_gf_pair_measure="Pearson r")
    tab<-output$kss_gf_pairs
    testthat::expect_false(grepl("Dunn test",tab,fixed=TRUE))
    testthat::expect_match(tab,"Permutation within the pair",fixed=TRUE)
    csv<-readLines(output$kss_gf_csv)
    testthat::expect_true(any(grepl("^# table 4: pairwise",csv)))
    testthat::expect_true(any(grepl("Dunn test",csv,fixed=TRUE)))
  })
})
