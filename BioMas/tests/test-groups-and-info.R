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

testthat::test_that("fr_group_styles gives every group its own marker, dash and shade", {
  g<-c("a","b","c","d")
  s<-fr_group_styles(g,"#e67e22","triangle-up")
  testthat::expect_identical(names(s$colour),g)
  testthat::expect_equal(length(unique(s$colour)),4)
  testthat::expect_equal(length(unique(s$symbol)),4)
  testthat::expect_equal(length(unique(s$dash)),4)
  testthat::expect_true(all(grepl("^triangle",s$symbol)))
  testthat::expect_identical(unname(s$symbol[["a"]]),"triangle-up")
  one<-fr_group_styles("All","#e74c3c","circle","solid")
  testthat::expect_identical(unname(one$colour),"#e74c3c")
  testthat::expect_identical(unname(one$symbol),"circle");testthat::expect_identical(unname(one$dash),"solid")
  free<-fr_group_styles(g,NULL,"square")
  testthat::expect_identical(free$colour,group_colours(g))
  testthat::expect_true(all(grepl("^square",free$symbol)))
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
    for(sym in c("\"circle\"","circle-open","circle-x","circle-cross"))testthat::expect_match(js,sym,fixed=TRUE)
    for(dash in c("\"dash\"","\"dot\"","\"dashdot\""))testthat::expect_match(js,dash,fixed=TRUE)
    testthat::expect_match(js,"KSS observed: F & old (mean +/- SD)",fixed=TRUE)
    testthat::expect_false(grepl("unvalidated",js,ignore.case=TRUE))
    session$setInputs(risk_overlay_sleep=TRUE,risk_overlay_scale="risk")
    jr<-paste(as.character(output$plt_risk),collapse="")
    testthat::expect_false(grepl("unvalidated",jr,ignore.case=TRUE))
    testthat::expect_match(jr,"Illustrative threshold",fixed=TRUE)
    jk<-paste(as.character(output$kss_plt_ts),collapse="")
    testthat::expect_false(grepl("unvalidated",jk,ignore.case=TRUE))
  })
})

testthat::test_that("every information popup has a formula-bearing body and resolvable references", {
  keys<-c("stat_unit","rmse","mae","bias","pearson","ccc_group","ccc_ind","ccc_subj","cross_ccc","calib","sim_spacing","sim_scale")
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
