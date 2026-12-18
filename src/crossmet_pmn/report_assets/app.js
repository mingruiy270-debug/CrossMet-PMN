/* Offline results viewer. All scientific values are read, never reranked or rescored. */
'use strict';
const meta=window.CM_DATA.meta;
const $=s=>document.querySelector(s), esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const dict={
  "en": {
    "overview": "Overview",
    "candidates": "Candidates",
    "evaluation": "Evaluation",
    "context": "Task & resource context",
    "sources": "Reproducibility & sources",
    "dossier": "Candidate dossier",
    "studies": "Studies",
    "search": "Search gene or stable ID",
    "method": "Method",
    "eligibility": "Evidence class",
    "all": "All measured genes",
    "eligible": "Extracellular / secreted (E1/E2)",
    "budget": "Candidate budget",
    "gene": "Gene",
    "rankE": "Extracellular-candidate rank",
    "rankA": "Rank among all genes",
    "score": "Score",
    "components": "Components",
    "status": "Evidence state",
    "unknown": "Not manually reviewed",
    "partial": "Selected evidence reviewed",
    "open": "Open scene",
    "scope": "Prioritisation from processed expression and annotation inputs",
    "frozen": "Explore candidate priorities and inspect the evidence behind each result.",
    "rows": "matching candidates",
    "of": "of",
    "prev": "Previous",
    "next": "Next",
    "details": "Candidate details",
    "scoring": "Score",
    "evidence": "Evidence",
    "sourceTab": "Sources",
    "close": "Close",
    "full": "Full dossier",
    "back": "Back to candidates",
    "noDossier": "Component scores are available. This gene has no detailed dossier in the selected study.",
    "scoreLimit": "Component values show how the ranking score is calculated. Bounds describe the effect of missing evidence. They are not confidence intervals.",
    "lower": "Ranking score",
    "upper": "Upper bound with missing evidence",
    "bound": "Bound interpretation",
    "assessable": "Current annotation assessable",
    "frozenQ": "Evidence class used for this ranking",
    "sourcePreview": "Open source record",
    "raw": "Technical record & exact values",
    "viewBoundary": "View Top-k including all ties",
    "clearBoundary": "Show all candidates in scope",
    "boundary": "Candidates included",
    "hidden": "This gene is outside the current selection. Search all measured genes to see its rank.",
    "showAll": "Show in full universe",
    "noResults": "No matching candidate in this measured universe.",
    "facts": "facts",
    "notMeasured": "Not measured in this scene",
    "noLabels": "Not evaluated — no strict labels",
    "known": "Recall measures how many known positives the shortlist recovers. The reference set is incomplete.",
    "allPos": "All positives",
    "measuredPos": "Measured positives",
    "eligiblePos": "Extracellular-supported positives",
    "hits": "Expected hits",
    "recallAll": "Recall / all",
    "recallMeasured": "Recall / measured",
    "recallEligible": "Recall / eligible",
    "qualifiedHits": "Eligible hits",
    "capacity": "Effective candidate count",
    "track": "Evaluation track",
    "noContext": "Additional analyses are not included in this report.",
    "history": "Additional analyses and their supporting results",
    "historyLimit": "Each analysis uses the cohort and statistical unit shown in its record.",
    "technical": "Result visualisations",
    "expand": "Interactive preview",
    "project": "Study reports",
    "subtitle": "Explore candidate priorities, understand their evidence, and inspect the sources behind each result.",
    "local": "Open Sources for data references and terms of use.",
    "candidatesN": "Measured candidates",
    "dossiersN": "Detailed dossiers",
    "methodsN": "Methods",
    "fixed": "Example candidates",
    "claim": "Candidate prioritisation & evidence audit",
    "pa1": "The source ranking uses primary tumour expression. Malignant cell identity is inferred. Liver has three known positives, two measured and one eligible. MIF counts among all three. Lung has no strict reference positives.",
    "op1": "The liver study uses a separate expression cohort and the same source and organ references as the CRC example. Candidates tied at the shortlist boundary share the remaining places.",
    "crc": "The joint ranking combines primary and lesion contrasts. Expression tests appear separately from the ranking score.",
    "sourceInfo": "Inspect the data and references behind each result. Links to publications require internet access.",
    "material": "Material",
    "count": "Records",
    "limitation": "Interpretation limit",
    "plotNoLabel": "No strict labels: no recovery estimate.",
    "retained": "Eligible top 20 across methods, including ties, plus measured example genes.",
    "sameFacts": "Facts are shared across methods; only ranking context changes.",
    "role": "Role",
    "species": "Species",
    "timepoint": "Timepoint",
    "mechanism": "Evidence / mechanism",
    "independence": "Independence",
    "usage": "Use",
    "origin": "Origin",
    "run": "This run",
    "family": "Study family",
    "unit": "Statistical unit",
    "original": "Original source locator",
    "notIncluded": "Other analysis configurations are not included.",
    "technicalNote": "Interactive views and downloadable figures show the same recorded results.",
    "more": "More",
    "NA": "NA — not defined",
    "strong": "Applicable comparison methods",
    "ref": "Reference set",
    "universe": "Candidate universe",
    "label": "Label version",
    "viewOnly": "CANDIDATE EVIDENCE",
    "load": "Loading local data…",
    "candidateRange": "Candidate scope",
    "eligibilityHelp": "What does this filter mean?",
    "eligibilityIntro": "Includes genes with extracellular or secretion support under the annotation rules used for this report. E1 and E2 are evidence categories, not confidence levels.",
    "elig_E1": "E1 · receptor evidence reviewed",
    "elig_E2": "E2 · receptor evidence unconfirmed",
    "elig_E3": "E3 · limited task suitability",
    "elig_E0": "E0 · no qualifying support",
    "desc_E1": "Extracellular/secretion support and reviewed receptor-related experimental evidence. This does not establish binding or PMN activity in this scenario.",
    "desc_E2": "Extracellular/secretion support without confirmed receptor-related experimental evidence. Database receiver records may still exist; their presence is not confirmation.",
    "desc_E3": "Indirect, predicted or contact-associated evidence does not meet this report’s extracellular candidate criteria.",
    "desc_E0": "The resources used here do not provide qualifying extracellular support. This does not prove that secretion is impossible.",
    "eligibilityCaveat": "The filter changes which genes appear. Scores and ranks stay fixed.",
    "inclusionWeight": "Selection weight",
    "showAllEligible": "Show all candidates in this scope",
    "sourceRecord": "Source record",
    "usedScore": "Scoring",
    "usedEligibility": "Shortlist eligibility",
    "usedBenchmark": "Evaluation",
    "methodsLabel": "Applicable methods",
    "receivers": "Receiver records",
    "unknownReceivers": "Unmeasured receiver records",
    "annotation": "Extracellular annotation",
    "availability": "Receiver availability",
    "workspace": "RESEARCH WORKSPACE",
    "localBadge": "OFFLINE",
    "licence": "The MIT licence covers the code. See the resource terms below for the datasets and annotations.",
    "componentsTitle": "Expression, source and organ-context evidence",
    "formalTitle": "Expression-difference statistics",
    "originalStatement": "Original statement",
    "sourceStatus": "Source verification",
    "originComputed": "Calculated from inputs",
    "originCurated": "Reviewed evidence",
    "originRule": "Annotation rule",
    "originResource": "Resource annotation"
  },
  "zh": {
    "overview": "研究概览",
    "candidates": "候选浏览",
    "evaluation": "评价与覆盖",
    "context": "任务与资源背景",
    "sources": "复现与来源",
    "dossier": "候选档案",
    "studies": "研究场景",
    "search": "搜索基因或稳定ID",
    "method": "方法",
    "eligibility": "证据类别",
    "all": "全部可测基因",
    "eligible": "胞外/分泌支持（E1/E2）",
    "budget": "候选数量",
    "gene": "基因",
    "rankE": "胞外候选名次",
    "rankA": "全部基因名次",
    "score": "分数",
    "components": "分量",
    "status": "证据状态",
    "unknown": "尚未人工核查",
    "partial": "已核查部分证据",
    "open": "打开场景",
    "scope": "基于处理后的表达与注释数据进行候选优先排序",
    "frozen": "浏览与比较候选因子，点击基因查看证据和来源。",
    "rows": "个匹配候选",
    "of": "共",
    "prev": "上一页",
    "next": "下一页",
    "details": "候选详情",
    "scoring": "评分",
    "evidence": "证据",
    "sourceTab": "来源",
    "close": "关闭",
    "full": "完整档案",
    "back": "返回候选列表",
    "noDossier": "可查看各项评分。此研究未收录该基因的详细档案。",
    "scoreLimit": "各分量用于计算排序分数。上下界反映证据缺失带来的取值范围，与置信区间含义不同。",
    "lower": "排序分数",
    "upper": "缺失证据下的分数上界",
    "bound": "界限含义",
    "assessable": "当前注释是否可评估",
    "frozenQ": "本次排序采用的证据类别",
    "sourcePreview": "查看来源记录",
    "raw": "技术记录与完整数值",
    "viewBoundary": "查看Top-k及完整并列",
    "clearBoundary": "查看此范围全部候选",
    "boundary": "纳入候选",
    "hidden": "该基因在当前筛选范围之外，切换到全部可测基因可查看名次。",
    "showAll": "在完整候选池中查看",
    "noResults": "此可测候选池中没有匹配记录。",
    "facts": "条事实",
    "notMeasured": "此场景未测",
    "noLabels": "未评价 — 无严格标签",
    "known": "召回率衡量入选基因覆盖已知阳性的比例。参考集仅包含已整理的阳性。",
    "allPos": "全部阳性",
    "measuredPos": "可测阳性",
    "eligiblePos": "胞外支持阳性",
    "hits": "期望命中数",
    "recallAll": "Recall / 全部",
    "recallMeasured": "Recall / 可测",
    "recallEligible": "Recall / 合资格",
    "qualifiedHits": "合资格命中",
    "capacity": "有效候选数",
    "track": "评价轨道",
    "noContext": "此报告未包含补充分析。",
    "history": "补充分析及其支持结果",
    "historyLimit": "各项分析的研究队列和统计单位见对应记录。",
    "technical": "结果图",
    "expand": "交互预览",
    "project": "研究报告",
    "subtitle": "浏览候选排序，理解证据状态，逐项查看结果依据。",
    "local": "在“复现与来源”中查看数据出处和使用条款。",
    "candidatesN": "可测候选",
    "dossiersN": "详细档案",
    "methodsN": "方法",
    "fixed": "示例候选",
    "claim": "候选因子优先排序与证据审计",
    "pa1": "源端排名使用原发肿瘤表达，恶性细胞身份为推定。肝侧 3 个已知阳性中，2 个可测，1 个合资格。未测的 MIF 计入总分母。肺侧严格参考集为空。",
    "op1": "该肝转移研究采用独立表达队列，来源与器官参考沿用 CRC 示例。边界并列的候选平分剩余名额。",
    "crc": "联合排序整合原发灶和转移灶的表达对比。表达检验结果与排序分数单独列示。",
    "sourceInfo": "查看各项结果对应的数据和文献。打开外部文献链接需要联网。",
    "material": "材料",
    "count": "记录数",
    "limitation": "解释边界",
    "plotNoLabel": "无严格标签，不能估计回收率。",
    "retained": "各方法合资格前 20 名的并集，含边界并列及可测的示例基因。",
    "sameFacts": "跨方法共享事实，方法切换只改变排名上下文。",
    "role": "分子角色",
    "species": "物种",
    "timepoint": "时点",
    "mechanism": "证据 / 机制类型",
    "independence": "独立性",
    "usage": "用途",
    "origin": "来源类型",
    "run": "本次运行",
    "family": "研究家族",
    "unit": "统计单位",
    "original": "原始来源定位",
    "notIncluded": "其他分析配置未包含于本报告。",
    "technicalNote": "交互预览和下载图件展示相同的已记录结果。",
    "more": "更多",
    "NA": "NA — 未定义",
    "strong": "适用对照方法",
    "ref": "参考集合",
    "universe": "候选宇宙",
    "label": "标签版本",
    "viewOnly": "候选证据",
    "load": "正在加载本地数据…",
    "candidateRange": "候选范围",
    "eligibilityHelp": "这些筛选条件是什么意思？",
    "eligibilityIntro": "根据本报告采用的注释规则，保留具有胞外或分泌支持的基因。E1和E2是证据类别，不是可信度等级。",
    "elig_E1": "E1 · 受体依据已核查",
    "elig_E2": "E2 · 受体依据待确认",
    "elig_E3": "E3 · 当前任务适配有限",
    "elig_E0": "E0 · 暂无合格支持",
    "desc_E1": "有胞外/分泌支持，并有经过核查的受体相关实验依据；不代表已证实本场景中的结合或PMN作用。",
    "desc_E2": "有胞外/分泌支持，但受体相关实验依据尚未确认。受体可来自数据库预测，也可能未知。",
    "desc_E3": "间接、预测或接触相关证据未满足本报告的胞外候选筛选条件。",
    "desc_E0": "本次使用的资源中没有合格胞外支持，不代表生物学上绝不分泌。",
    "eligibilityCaveat": "筛选只改变显示的基因范围，保留原分数与名次。",
    "inclusionWeight": "纳入权重",
    "showAllEligible": "查看此范围全部候选",
    "sourceRecord": "来源记录",
    "usedScore": "用于评分",
    "usedEligibility": "用于候选筛选",
    "usedBenchmark": "用于评价",
    "methodsLabel": "适用方法",
    "receivers": "受体记录数",
    "unknownReceivers": "未测受体记录数",
    "annotation": "胞外注释",
    "availability": "受体可用性",
    "workspace": "研究工作区",
    "localBadge": "离线",
    "licence": "代码采用 MIT 许可。各数据集和注释的使用条件见下方资源声明。",
    "componentsTitle": "表达、来源与靶器官背景证据",
    "formalTitle": "表达差异统计",
    "originalStatement": "原始表述",
    "sourceStatus": "来源核对状态",
    "originComputed": "输入数据计算",
    "originCurated": "已核查证据",
    "originRule": "注释规则",
    "originResource": "资源注释"
  }
};
function evidenceBadge(code,assessable='True'){return '<span class="pill evidence-class" title="'+esc(t('desc_'+code))+'">'+esc(t('elig_'+code))+'</span>'+(assessable==='False'?pill(state.lang==='zh'?'当前注释待确认':'Current annotation unresolved'):'');}
function eligibilityGuide(){return '<details class="eligibility-guide"><summary>'+esc(t('eligibilityHelp'))+'</summary><p>'+esc(t('eligibilityIntro'))+'</p><dl>'+['E1','E2','E3','E0'].map(e=>'<dt>'+esc(t('elig_'+e))+'</dt><dd>'+esc(t('desc_'+e))+'</dd>').join('')+'</dl><p>'+esc(t('eligibilityCaveat'))+'</p></details>';}
function methodName(m){const names=state.lang==='zh'?{D1:'联合证据整合',source_D:'来源端证据整合',S_K:'来源与器官背景',D_only:'表达证据',primary_only:'原发灶表达排序',S_only:'来源证据',K_only:'器官背景',D_S:'表达与来源',primary_effect:'原发灶表达效应',simple_expression:'病灶表达效应',secretome_only:'胞外注释',domain_Borda:'平均域名次',source_release:'来源支持对照'}:{D1:'Joint evidence',source_D:'Source-led evidence',S_K:'Source + organ context',D_only:'Expression evidence',primary_only:'Primary expression rank',S_only:'Source evidence',K_only:'Organ context',D_S:'Expression + source',primary_effect:'Primary expression effect',simple_expression:'Lesion expression effect',secretome_only:'Extracellular annotation',domain_Borda:'Mean domain ranks',source_release:'Source-support comparator'};return (names[m]||m)+' ('+m.replace('S_K','S+K')+')';}
function friendlyState(v){if(typeof v==='string'&&v.startsWith('original_checked_'))return (state.lang==='zh'?'文献核查日期 · ':'Evidence checked · ')+v.slice('original_checked_'.length);const terms={
inherited_checked:['Existing results checked','已有结果已核对'],inherited_putative_source_context:['Source identity inferred from a reference','来源身份为参考推定'],inherited_adjudication_scope_checked:['Evidence scope checked','证据适用范围已核对'],frozen_resource_checked_not_experimental_adjudication:['Resource annotation checked; no experimental adjudication','资源注释已核对，未经实验裁定'],frozen_label_original_scope_rechecked:['Reference-positive evidence scope checked','参考阳性证据适用范围已核对'],
queried_supported:['Supported by current annotation','当前注释有支持'],queried_no_qualifying_record:['No qualifying annotation in these resources','资源中暂无合格注释'],no_known_receiver:['No qualifying receptor record found','未检索到合格受体记录'],
computed_current_run:['Calculated for this analysis','本次分析计算'],computed:['Calculated evidence','计算证据'],curated:['Reviewed evidence','已核查证据'],rule_generated:['Annotation rule','注释规则'],
shared_frozen_inputs_not_new_study:['Shared input resources','共享输入资源'],not_applicable:['Not applicable','不适用'],unknown:['Unknown','未知'],unreviewed:['Not manually reviewed','尚未人工核查'],partial_review:['Selected evidence reviewed','已核查部分证据'],
measured_available_receiver:['Some receptors meet expression-availability criteria','部分受体满足表达可用性条件'],measured_no_available_receiver:['Measured; none meet availability criteria','已测量；均未达到可用性标准'],partial_unknown_receiver:['Some receptor availability is unknown','部分受体可用性未知'],
reconstructed_conditional:['Range for missing evidence; not a confidence interval','缺失证据范围，非置信区间'],source_projection_verified:['Included source records checked','已核对随附来源记录'],loaded_input_projection:['Matched to analysis input','已匹配分析输入'],runtime_rule_evaluated:['Rule evaluated on this input','已根据输入检查规则'],
inherited_fact_projection_checked_not_new_original_review:['Curated source record','已核查的来源记录'],inherited_context_checked_not_refitted:['Reported expression statistics','表达统计结果']
};return terms[v]?.[state.lang==='zh'?1:0]||trState(v);}
function taskLabel(k){
 const tasks={single_contrast_comparison:[`Single-contrast comparison`,`单对比比较`],common_ligand_lesion_target_projection:['Ligand projections in lesions','病灶共同配体投影'],source_compartment_concordance:['Source compartment concordance','来源区室一致性'],single_contrast_static_background_diagnostic:['Single-contrast comparisons','单对比比较'],exploratory_profile_adoption_decision:['Exploratory ranking comparison','探索性排序比较'],fixed_future_organ_association:['Organ of recurrence','复发器官关联'],resource_dependence_not_accuracy:['Sensitivity to resource selection','资源敏感性']};
 return tasks[k]?.[state.lang==='zh'?1:0]||readable(k);
}
function readable(value){
 const labels={
  donor:'Donor',
  'patient;not_cell_or_bootstrap_draw':'Patient',
  'paired_donor;agreement_summarized_across_candidates':'Paired donor, summarised across candidates',
  'three_dependent_LOO_scenarios_not_independent_studies':'Three overlapping leave-one-study-out comparisons',
  'candidate_gene;resource_profile_not_independent_study':'Candidate gene',
  'gene_correlation;B_is_reference_draws_not_donors':'Gene correlation (B reference draws)',
  'context_or_sensitivity_only;not_independent_new_experiment':'Sensitivity analysis or contextual evidence from the study.',
  exploratory_comparison_only:'Exploratory comparison. The main ranking uses the single-study profile.',
  not_PMN_recovery:'This analysis addresses a separate biological question.',
  'input used in this run':'',
  'same frozen knowledge/qualification source':'The same resource informs scoring and eligibility.',
  'specific dependency must be established; annotation is not independence':'Overlap with the ranking data is unknown.',
  'same edge decisions contributed to frozen K':'These receptor decisions also contribute to the organ component K.',
  'no comprehensive input-overlap adjudication; not an independent validation claim':'Overlap with the ranking data is unknown.',
  'original LCM cohort reused by PA1; not a second independent experiment':'The source analysis uses the same LCM cohort.',
  'GSE14297 explicitly used in original Methods 2.3':'The original study used GSE14297 (Methods 2.3).'
 };
 return labels[value]??value;
}
function factTitle(f){
 const zh=state.lang==='zh';
 const titles={
  components:t('componentsTitle'),formal_context:t('formalTitle'),
  UNREVIEWED_NOT_NEGATIVE:zh?'该候选的机制证据尚未整理':'Mechanistic evidence has not been assessed for this candidate',
  NO_RECEIVER:zh?'受体未知时，符合胞外注释的候选仍可列入 E2':'An annotated extracellular candidate can qualify for E2 with no known receptor',
  PARTIAL_SOURCE:zh?'缺失的谱系保留原有权重，以分数上下界展示':'Missing lineage measurements retain their weight in the score bounds',
  PA1_identity:zh?'依据参考数据推定恶性上皮身份':'Malignant epithelial identity inferred from reference data',
  LCM:zh?'显微切割样本中的来源区室一致性':'Source compartment concordance in microdissected samples',
  lineage_context:zh?'供者层面的来源与局部细胞表达':'Donor-level expression in source or local cell populations',
  registered_edge_adjudication:zh?'受体选择及实验依据':'Receptor selection and experimental evidence',
  protein_and_source:zh?'蛋白检测与细胞来源注释':'Protein detection and source annotations',
  curated_AHCY_FROZEN_QUALIFICATION:zh?'AHCY 在所用 HPA 参考中缺少合格胞外注释，归为 E0':'AHCY lacks a qualifying extracellular annotation in the HPA reference (E0)'
 };
 if(f.assertion_id.startsWith('frozen_label_'))return zh?'该癌种与器官的来源因子参考证据':'Source factor evidence for this cancer and organ';
 return titles[f.assertion_id]||f.assertion_text;
}
const defaults={scene:document.body.dataset.initialScene||'',view:'overview',method:'',track:'eligible',budget:'20',q:'',gene:'',page:0,tab:'scoring',lang:'en',boundary:false,sort:'rank_all',desc:false};
let state={...defaults};
let currentRows=[],evidence={},renderSerial=0,domainRows={},listScroll=0;
const t=k=>dict[state.lang][k]||k, n=v=>v==='NA'||v===undefined?t('NA'):Number(v).toLocaleString(state.lang==='zh'?'zh-CN':'en-US',{maximumFractionDigits:5});
const trState=v=>state.lang==='en'?({unreviewed:'Not organised',partial_review:'Scoped review',True:'Yes',False:'No',no_known_receiver:'No known receiver',mapping_ambiguous:'Ambiguous mapping',unassessable_ambiguous_symbol:'Unassessable ambiguous symbol',queried_no_qualifying_record:'Queried: no qualifying annotation',queried_supported:'Queried: supported',measured_available_receiver:'Measured receiver availability',measured_no_available_receiver:'Measured: no available receiver',reconstructed_conditional:'Reconstructed conditional bounds'}[v]||v):({unreviewed:'尚未整理',partial_review:'范围内核查',not_applicable:'不适用',unknown:'未知',shared:'共享',True:'是',False:'否',no_known_receiver:'无已知受体',mapping_ambiguous:'映射歧义',unassessable_ambiguous_symbol:'符号歧义不可评估',queried_no_qualifying_record:'查询后无合格注释',queried_supported:'查询有支持',inherited_context_checked_not_refitted:'已有统计结果',reconstructed_conditional:'已重建条件界'}[v]||v);
function expandData(d){if(d.rows)return d.rows.map(row=>Object.fromEntries(d.fields.map((k,i)=>[k,row[i]])));return Array.from({length:d.count},(_,i)=>Object.fromEntries(d.fields.map((k,j)=>{const c=d.columns[j];return [k,'constant'in c?c.constant:c.dictionary?c.dictionary[c.codes[i]]:c.values[i]];})));}
function scene(){return meta.scenes.find(s=>s.id===state.scene);}
function sync(){const p=new URLSearchParams();for(const k of Object.keys(state))p.set(k,state[k]);location.hash=p.toString();}
function restore(){const p=new URLSearchParams(location.hash.slice(1));state={...defaults};for(const k of Object.keys(state))if(p.has(k)){let v=p.get(k);state[k]=['boundary','desc'].includes(k)?v==='true':k==='page'?Math.max(0,parseInt(v)||0):v;}if(!dict[state.lang])state.lang='en';if(!['gene','rank_all','rank_eligible','score_lower'].includes(state.sort))state.sort='rank_all';if(!['overview','candidates','evaluation','context','sources','dossier'].includes(state.view))state.view='overview';if(!['10','20','50','100'].includes(state.budget))state.budget='20';if(!['all','eligible'].includes(state.track))state.track='eligible';if(!['scoring','evidence','sourceTab'].includes(state.tab))state.tab='scoring';}
function go(obj){clearTimeout(searchTimer);if(state.view==='candidates')listScroll=$('.table-wrap')?.scrollTop||0;if((obj.scene&&obj.scene!==state.scene)||(obj.page!==undefined&&obj.page!==state.page))listScroll=0;if(obj.view&&obj.view!=='overview'&&!scene())obj={scene:meta.scenes[0].id,...obj};Object.assign(state,obj);sync();}
function link(text,act,value,cls=''){return '<button class="'+cls+'" data-act="'+act+'" data-value="'+esc(value)+'">'+esc(text)+'</button>';}
function pill(s){return '<span class="pill">'+esc(s)+'</span>';}
function load(file,key){if(window.CM_DATA[key]!==undefined)return Promise.resolve(window.CM_DATA[key]);return new Promise((resolve,reject)=>{const s=document.createElement('script');s.src=file;s.onload=()=>window.CM_DATA[key]!==undefined?resolve(window.CM_DATA[key]):reject(Error('Missing local data '+key));s.onerror=()=>reject(Error('Cannot load '+file));document.head.appendChild(s);});}
function header(title,desc,kicker=''){return '<div class="page-head"><div><div class="kicker">'+esc(kicker||t('viewOnly'))+'</div><h1>'+esc(title)+'</h1><p class="description">'+esc(desc)+'</p></div></div>';}
function stats(arr){return '<div class="summary-grid">'+arr.map(([label,value,sub])=>'<div class="stat"><small>'+esc(label)+'</small><strong>'+esc(value)+'</strong><small>'+esc(sub||'')+'</small></div>').join('')+'</div>';}
function limitation(s){
 const zh=state.lang==='zh';
 if(meta.run.analysis_scope==='specimen_exploratory')return zh?
 '乳腺癌来源表达取自 GSE176078，肺受体与资格沿用 CRC 参考。GSE42568 标本的供者独立性和配对关系尚不明确，因此只报告探索性排序。重复取样和未知批次可能影响排名。':
 'Source expression comes from GSE176078. Lung receptors and eligibility use the CRC reference. Donor independence and pairing in GSE42568 are uncertain, so the ranking is exploratory. Repeated sampling or unrecorded batches may affect ranks.';
 if(meta.run.admission?.upstream_model_refitted)return zh?'使用 CEL 经 RMA 预处理后拟合的表达统计量，来源和器官参考保持不变。':'Expression statistics come from a model fitted to RMA-processed CEL data. The source and organ references stay fixed.';
 if(meta.run.schema_version==='6D.1')return zh?'使用提供的表达统计量或分量及指定的来源和器官参考。':'The ranking uses the supplied expression statistics or components and the selected source and organ references.';
 return t(s.family==='PA1'?'pa1':s.family==='OP1'?'op1':'crc');
}
function sidebar(){
 const zh=state.lang==='zh';
 $('#offline-text').textContent=zh?'离线':'Offline';
 $('.side-subtitle').textContent=zh?'候选因子优先排序与证据审计':'Candidate prioritisation & evidence audit';
 for(const el of document.querySelectorAll('.rail-logo, .brand'))el.href='index.html'+(zh?'#lang=zh':'');
 $('.sidebar>.eyebrow').textContent=t('workspace');
 $('.local-badge').textContent=t('localBadge');
 document.querySelectorAll('.rail-button').forEach(b=>{
   b.classList.toggle('active',b.dataset.value===state.view);
   const names=zh?{candidates:'候选',evaluation:'评价',sources:'来源'}:{candidates:'Explore',evaluation:'Evaluate',sources:'Sources'};
   b.querySelector('small').textContent=names[b.dataset.value];
 });
 document.documentElement.lang=zh?'zh-CN':'en';
 $('#lang').textContent=zh?'EN':'中文';
 $('#lang').setAttribute('aria-label',zh?'Switch to English':'切换到中文');
 $('#side-note').textContent=t('local');
 const selected=scene();
 $('#breadcrumb').textContent=selected?[selected.cancer,selected.study,targetName(selected.target)].join(' / '):t('project');
 $('#studies').innerHTML='<div class="section-label">'+esc(t('studies'))+'</div>'+meta.scenes.map((s,i)=>{
   const heading=i===0||s.study!==meta.scenes[i-1].study?'<div class="study-label">'+esc(s.study)+'</div>':'';
   return heading+link(targetName(s.target),'scene',s.id,'study-link '+(s.id===state.scene?'active':''));
 }).join('');
 $('#navigation').innerHTML=['overview','candidates','evaluation','context','sources'].map((k,i)=>
   link(['◫','≡','▥','◇','↗'][i]+'  '+t(k),'view',k,'nav-link '+(selected&&state.view===k?'active':''))).join('');
}
function targetName(organ){
 return state.lang==='zh'?({Lung:'肺',Liver:'肝'}[organ]||organ):organ;
}
function home(){
 const zh=state.lang==='zh';
 const cards=meta.scenes.map(s=>`
   <article class="study-card">
     <div class="case-head">
       <span class="study-tag" data-cancer="${esc(s.cancer)}">${esc(s.cancer)}</span>
       <span class="case-organs">${esc(s.study)}</span>
     </div>
     <h3>${esc(targetName(s.target))}</h3>
     <div class="case-foot">
       <small>${esc(n(s.n_candidates))} ${zh?'个可测候选':'measured candidates'} · ${s.methods.length} ${zh?'种方法':'methods'}</small>
       <button type="button" data-act="scene" data-value="${esc(s.id)}" aria-label="${zh?'查看候选':'Explore'} · ${esc(targetName(s.target))}">
         ${zh?'查看候选':'Explore'}<svg class="home-arrow" aria-hidden="true" viewBox="0 0 24 24"><path d="M4 12H20M13 5l7 7-7 7"/></svg>
       </button>
     </div>
   </article>`).join('');
 return `<div class="study-landing">
   <div class="intro-banner"><img src="assets/logo.svg" alt="">
     <div class="identity-copy"><h1 class="identity-name">CrossMet<span>-PMN</span></h1>
       <p>${zh?'候选因子优先排序与证据审计':'Candidate prioritisation &amp; evidence audit'}</p>
     </div>
   </div>
   <h2>${zh?'选择靶器官':'Select a target organ'}</h2>
   <p>${esc(inputIdentity())}</p>
   <div class="cards">${cards}</div>
   <p class="study-note">${esc(limitation(meta.scenes[0]))}</p>
 </div>`;
}
function fixedButtons(){return ['TIMP1','VEGFA','MXRA5','AHCY'].map(g=>currentRows.some(r=>r.gene===g)?link(g,'geneName',g):pill(g+' · '+t('notMeasured'))).join(' ');}
function inputIdentity(){
 const zh=state.lang==='zh';
 if(meta.run.analysis_scope==='specimen_exploratory')return zh?'CEL/RMA · 乳腺标本探索性分析':'CEL/RMA · Exploratory analysis of breast specimens';
 if(meta.run.admission?.upstream_model_refitted)return zh?'CEL/RMA 表达模型':'Expression model fitted to CEL/RMA data';
 if(meta.run.schema_version==='6D.1')return zh?'自定义输入与指定参考':'User-supplied inputs and references';
 return zh?'研究提供的处理后数据':'Study data processed by the original investigators';
}
function inputSummary(s){
 const zh=state.lang==='zh',a=meta.run.admission||{},e=s.evaluation?.[0];
 const supplied=meta.run.label_status!=='not_provided';
 const label=!supplied?(zh?'未提供适用评价标签':'Applicable labels not provided'):e&&Number(e.all_positives)===0?(zh?'严格参考集为空':'Empty strict reference set'):e?(zh?'已提供严格参考集':'Strict reference positives supplied'):(zh?'标签状态未登记':'Label status not recorded');
 const info=[[zh?'输入与预处理':'Input & preprocessing',a.upstream_expression?.preprocessing||(meta.run.schema_version==='6A.1'?(zh?'研究提供的处理后数据':'Author-processed data'):a.model?.scale||'not recorded')],['Profile',meta.run.profile||(s.methods.includes('D1')?'joint / source':'source')],[zh?'参考背景':'Reference background',a.background_id||s.family+' reference'],[zh?'评价标签':'Evaluation labels',label]];
 if(a.input_genes!==undefined){info.push([zh?'完整表达 → 整合宇宙':'Expression → integrated universe',n(a.input_genes)+' → '+n(a.integrable_genes)]);info.push([zh?'背景未覆盖':'Not covered by background',n(a.excluded?.background_not_covered||0)]);info.push([zh?'整合池内来源读出缺失':'Missing source readout within integrated universe',n(s.source_readout_missing_candidates)]);}
 else info.push([zh?'覆盖范围':'Coverage scope',zh?'候选范围与排除依据见来源记录':'See source records for the candidate set and exclusions.']);
 if(meta.run.analysis_scope==='specimen_exploratory')info.push([zh?'统计单位与推断':'Unit & inference',n(a.upstream_expression?.summary?.analysis_units)+(zh?' 份标本。供者独立性未核实，未开展正式推断。':' specimens. Donor independence is unknown. No formal inference was performed.')]);
 return '<div class="panel input-summary"><h2>'+esc(zh?'输入、覆盖与评价范围':'Inputs, coverage and evaluation')+'</h2>'+dl(info)+'</div>';
}
function overview(s){return header(s.study+' / '+s.target,inputIdentity(),s.cancer+' · '+t('overview'))+inputSummary(s)+(meta.run.schema_version==='6D.1'?'<div class="panel"><h2>'+esc(state.lang==='zh'?'输入与覆盖明细':'Input records and coverage')+'</h2>'+raw(meta.run.admission)+'<a href="sources/admission_background.json" download>Input coverage & background references / 输入覆盖与背景参考</a></div>':'')+stats([[t('candidatesN'),s.n_candidates.toLocaleString(),s.universe],[t('dossiersN'),s.n_dossiers.toLocaleString(),t('retained')],[t('methodsN'),s.methods.length,t('strong')]])+'<div class="notice">'+esc(limitation(s))+'</div><div class="panel"><h2>'+esc(t('fixed'))+'</h2><div class="quality-row">'+fixedButtons()+'</div><p class="muted">'+esc(t('sameFacts'))+'</p>'+link(t('candidates'),'view','candidates')+'</div><div class="panel"><h2>'+esc(t('method'))+'</h2><div class="quality-row">'+s.methods.map(m=>pill(methodName(m))).join('')+'</div><p>'+esc(t('scoreLimit'))+'</p></div>';}
function toolbar(s,evalMode=false){return '<div class="toolbar">'+(!evalMode?'<label class="search">'+esc(t('search'))+'<input id="search" type="search" value="'+esc(state.q)+'" placeholder="e.g. MXRA5 / NCBIGene:25878"></label><label>'+esc(t('method'))+'<select id="method">'+s.methods.map(m=>'<option value="'+esc(m)+'" '+(m===state.method?'selected':'')+'>'+esc(methodName(m))+'</option>').join('')+'</select></label>':'')+'<label>'+esc(t(evalMode?'track':'candidateRange'))+'<select id="track"><option value="eligible" '+(state.track==='eligible'?'selected':'')+'>'+esc(t('eligible'))+'</option><option value="all" '+(state.track==='all'?'selected':'')+'>'+esc(t('all'))+'</option></select></label><label>'+esc(t('budget'))+'<span class="segmented">'+[10,20,50,100].map(k=>link(k,'budget',k,k==state.budget?'active':'')).join('')+'</span></label></div>';}
function fieldsort(f,label,cls=''){return '<th class="'+cls+'">'+link(t(label),'sort',f,'sort')+'</th>';}
function minicomponents(r){
 const zh=state.lang==='zh';
 if(['primary_effect','simple_expression'].includes(r.method))return pill(zh?'表达效应原值':'Expression effect');
 if(r.method==='domain_Borda')return pill(['PA1','LOCAL_source'].includes(r.family)?'Borda P/S/K':'Borda D/S/K');
 const components={D1:'DSK',source_D:'PSK',primary_only:'P',D_only:'D',S_only:'S',K_only:'K',S_K:'SK',D_S:'DS',secretome_only:'a',source_release:'PS'}[r.method]||'';
 const fields={D:r.D_lower,P:r.Primary,S:r.S_lower,K:r.K_lower,a:r.a_lower};
 const parts=[...components],css={D:'d',P:'d',S:'s',K:'k',a:'k'};
 const vals=parts.map(c=>'<span class="domain-chip '+css[c]+'">'+c+' '+esc(n(fields[c]))+'</span>');
 return '<span class="domain-values">'+vals.join('')+'</span>';
}
function candidateTable(){
 const query=state.q.trim().toUpperCase(),weight='w'+state.budget+'_'+state.track;
 const match=r=>!query||r.gene.toUpperCase().includes(query)||r.candidate_id.toUpperCase().includes(query);
 let all=currentRows.filter(match),rr=all.filter(r=>(state.track==='all'||['E1','E2'].includes(r.eligibility_frozen))&&(!state.boundary||Number(r[weight])>0));
 const key=state.sort;rr.sort((a,b)=>{const aa=a[key],bb=b[key];if(aa==='NA')return bb==='NA'?0:1;if(bb==='NA')return -1;const d=Number.isFinite(Number(aa))&&Number.isFinite(Number(bb))?Number(aa)-Number(bb):String(aa).localeCompare(String(bb));return (state.desc?-1:1)*d||a.candidate_id.localeCompare(b.candidate_id);});
 const total=rr.length;state.page=Math.min(state.page,Math.max(0,Math.ceil(total/50)-1));rr=rr.slice(state.page*50,state.page*50+50);
 let warning=!total&&all.length?'<div class="notice">'+esc(t('hidden'))+' '+link(t('showAll'),'all','')+'</div>':'';
 const boundary=currentRows.filter(r=>Number(r[weight])>0), bw=boundary.reduce((a,r)=>a+Number(r[weight]),0);
 return warning+'<div class="quality-row">'+link(t(state.boundary?'clearBoundary':'viewBoundary'),'boundary','')+pill(t('boundary')+': '+boundary.length+' / '+t('capacity')+': '+n(bw))+'</div><div class="panel flush"><div class="table-wrap"><table id="candidate-table"><thead><tr>'+fieldsort('gene','gene')+fieldsort('rank_eligible','rankE','num')+fieldsort('rank_all','rankA','num')+fieldsort('score_lower','score','num')+'<th>'+esc(t('components'))+'</th><th>'+esc(t('eligibility'))+'</th><th>'+esc(t('status'))+'</th><th class="num">'+esc(t('inclusionWeight'))+'</th></tr></thead><tbody>'+rr.map(r=>'<tr class="'+(r.candidate_id===state.gene?'selected':'')+'"><td class="gene-cell">'+link(r.gene,'gene',r.candidate_id,'gene-button')+'</td><td class="num">'+esc(n(r.rank_eligible))+'</td><td class="num">'+esc(n(r.rank_all))+'</td><td class="num" title="'+esc(r.score_lower)+'">'+esc(n(r.score_lower))+'</td><td>'+minicomponents(r)+'</td><td>'+evidenceBadge(r.eligibility_frozen,r.eligibility_current_assessable)+'</td><td>'+pill(evidence.dossiers?.find(d=>d.candidate_id===r.candidate_id)?.manual_status==='partial_review'?t('partial'):t('unknown'))+'</td><td class="num">'+esc(n(r[weight]))+'</td></tr>').join('')+'</tbody></table>'+(!rr.length&&!all.length?'<div class="empty">'+esc(t('noResults'))+'</div>':'')+'</div><div class="table-footer"><span>'+total.toLocaleString()+' '+esc(t('rows'))+' · '+esc(t('sameFacts'))+'</span><span>'+link('‹','page',Math.max(0,state.page-1))+' '+(state.page+1)+' / '+Math.max(1,Math.ceil(total/50))+' '+link('›','page',Math.min(Math.max(0,Math.ceil(total/50)-1),state.page+1))+'</span></div></div>';
}
function candidates(s){return header(t('candidates'),t('frozen'),s.study+' / '+s.target)+toolbar(s)+eligibilityGuide()+'<div class="legend"><span style="--color:#597D9B">D / P</span><span style="--color:#73886B">S</span><span style="--color:#A17688">K</span></div><div id="candidate-area">'+candidateTable()+'</div>';}
function dl(items){return '<dl>'+items.map(([a,b])=>'<dt>'+esc(a)+'</dt><dd>'+esc(b)+'</dd>').join('')+'</dl>';}
function raw(v){return '<details><summary>'+esc(t('raw'))+'</summary><pre>'+esc(JSON.stringify(v,null,2))+'</pre></details>';}
function factCard(f,sourceMode=false){
 const zh=state.lang==='zh',source=evidence.sources?.[f.evidence_id];
 const url=f.source_kind==='primary_literature'&&/^https?:\/\//.test(f.source_path_or_doi)?'<a href="'+esc(f.source_path_or_doi)+'" target="_blank" rel="noopener noreferrer">'+esc(f.source_path_or_doi)+'</a>':'';
 const labels={
  human_scoped_review_in_prior_stages:'Curated study evidence',current_run:'Calculated from these inputs',
  source_candidate:'Source candidate',human_input:'Human',shared:zh?'共享':'Shared',
  'human_input;experimental_species_separate':'Human data, assay species specified separately',
  not_a_premetastatic_patient_measurement:'No premetastatic patient measurement',
  C1_manual_edge_review:'Curated receptor records',HPA_C1_frozen:'Human Protein Atlas',
  direct_physical_binding:'Physical binding',indirect_pathway_association:'Indirect pathway association',
  per_edge_interpretation:'See individual receptor records',unverified:zh?'未核实':'Unverified',
  historical_C1_knowledge_adjudication:'Organ reference and eligibility',
  'K-containing methods;historical edge removal/retention':'Methods using the organ component K',
  interpretation_only:zh?'仅用于解释':'Interpretation only'
 };
 const label=v=>labels[v]??friendlyState(v);
 const uses=[['usedScore',f.used_in_score],['usedEligibility',f.used_in_eligibility],['usedBenchmark',f.used_in_benchmark]].filter(([,v])=>v==='True').map(([k])=>t(k));
 const records=[[t('role'),f.role],[t('species'),f.species],[t('timepoint'),f.timepoint],[t('mechanism'),f.edge_evidence_type],[t('family'),f.evidence_family_id],[t('independence'),f.independence_status]].filter(([,v])=>v&&v!=='not_applicable').map(([k,v])=>[k,label(v)]);
 records.push([t('usage'),uses.length?uses.join(' · '):labels.interpretation_only]);
 if(uses.length&&f.usage_methods!=='not_applicable')records.push([t('methodsLabel'),labels[f.usage_methods]||f.usage_methods.split(';').join(', ')]);
 const notes={
  components:meta.run.analysis_scope==='specimen_exploratory'?limitation(scene()):t('scoreLimit'),
  formal_context:zh?'表达检验单独展示，不参与评分。':'Expression tests are shown separately from candidate ranking.',
  curated_MXRA5_UNVERIFIED_RECEPTOR:zh?'AGER 和 AXL 作为网络预测保留在 14 个受体单元中。所引实验未检测这两种结合。':'AGER and AXL count among the 14 receptor units as network predictions in the GSE41258 example. The cited experiment did not test binding to either receptor.',
  registered_edge_adjudication:f.gene==='GDF15'?'GFRAL binds GDF15 and RET mediates signalling. They count as one receptor unit.':'Receptor selection determines which expression measurements enter K. Physical binding is assessed separately.',
  protein_and_source:'Detection alone does not establish a secretion route. A database interaction can be a prediction.',
  LCM:'Of 67 candidates, 53 had an assessable direction and 48 agreed with the source prediction.',
  lineage_context:'Local production in the lung remains possible. These samples do not measure premetastatic CRC tissue.',
  OP1_measurement:'The measurements include mixed cell lines. Epithelial markers alone cannot establish malignancy.',
  PA1_identity:'The reference identifies putative malignant cells without DNA confirmation.',
  curated_TIMP1_GSE14297_SHARED:'TIMP1 discovery and the GSE14297 comparison share expression data.',
  curated_AHCY_FROZEN_QUALIFICATION:'The annotation concerns catalogue coverage. Blood detection alone cannot determine the route of release.'
 };
 const note=notes[f.assertion_id]??(f.origin_type==='rule_generated'?'':f.interpretation_limit);
 const overlap=readable(f.independence_reason);
 const info=dl(records)+(overlap?'<p>'+esc(overlap)+'</p>':'')+(note?'<div class="notice">'+esc(note)+'</div>':'');
 const record='<details '+(sourceMode?'open':'')+'><summary>'+esc(t('sourcePreview'))+'</summary><p>'+esc(f.source_locator)+'</p>'+url+'<pre>'+esc(JSON.stringify(source,null,2))+'</pre><p>'+esc(label(f.source_verification_status))+' · '+esc(label(f.result_generation))+'</p></details>';
 return '<article class="fact"><div class="quality-row">'+pill(f.assertion_id==='formal_context'?label(f.result_generation):label(f.status))+(f.origin_type==='computed'?'':pill(label(f.origin_type)))+'</div><h3>'+esc(factTitle(f))+'</h3>'+(sourceMode?'':info)+record+raw(f)+'</article>';
}
function scoreContent(r){let vals=[],labels=[];if(r.method==='D1'){labels=['D / 3','S / 3','K / 3'];vals=[Number(r.D_lower)/3,Number(r.S_lower)/3,Number(r.K_lower)/3];}if(r.method==='source_D'){labels=['P / 3','S / 3','K / 3'];vals=[Number(r.Primary)/3,Number(r.S_lower)/3,Number(r.K_lower)/3];}if(r.method==='S_K'){labels=['S / 2','K / 2'];vals=[Number(r.S_lower)/2,Number(r.K_lower)/2];}
let chart=vals.length?'<div class="quality-row">'+labels.map((l,i)=>pill(l+' = '+n(vals[i]))).join('')+'</div>':'<div class="notice">'+esc(r.method==='domain_Borda'?((r.family==='PA1'||r.family==='LOCAL_source')?'Borda: mean domain ranks P / S / K; raw score retained.':'Borda: mean domain ranks D / S / K; raw score retained.'):methodName(r.method))+'</div>';
if(r.method==='domain_Borda')chart+='<div class="panel">'+dl(Object.entries(domainRows).map(([m,rs])=>[m+' · full-pool rank',n(rs.find(z=>z.candidate_id===r.candidate_id)?.rank_all)]))+'</div>';
return dl([[t('rankE'),n(r.rank_eligible)],[t('rankA'),n(r.rank_all)],[t('lower'),n(r.score_lower)],[t('upper'),n(r.score_upper)],[t('bound'),friendlyState(r.bound_status)],[t('frozenQ'),t('elig_'+r.eligibility_frozen)],[t('assessable'),trState(r.eligibility_current_assessable)]])+chart+'<div class="notice">'+esc(t('scoreLimit'))+'</div>'+dl([[t('annotation'),friendlyState(r.a_state)],[t('availability'),friendlyState(r.b_state)],[t('receivers'),r.n_receivers],[t('unknownReceivers'),r.n_unknown_receivers]])+raw(r);}
function detailContent(full=false){const r=currentRows.find(r=>r.candidate_id===state.gene);if(!r)return link('×','close','','close')+'<div class="empty">'+esc(t('notMeasured'))+'</div>';const dd=evidence.dossiers?.find(d=>d.candidate_id===r.candidate_id);const facts=(dd?.evidence_ids||[]).map(id=>evidence.facts.find(f=>f.evidence_id===id));
return '<div class="detail-head"><div><div class="eyebrow">'+esc(t('details'))+'</div><h2>'+esc(r.gene)+'</h2><code>'+esc(r.candidate_id)+'</code><p class="muted">'+esc(r.target)+' · '+esc(r.method)+'</p></div>'+link('×','close','','close')+'</div><div class="quality-row">'+evidenceBadge(r.eligibility_frozen,r.eligibility_current_assessable)+pill(dd?friendlyState(dd.manual_status):t('unknown'))+'</div>'+(!full?link(t('full'),'full',''):'')+'<div class="tabs">'+['scoring','evidence','sourceTab'].map(k=>link(t(k),'tab',k,state.tab===k?'active':'')).join('')+'</div>'+(state.tab==='scoring'?scoreContent(r):'<p class="muted">'+esc(t('sameFacts'))+'</p>'+(!dd?'<div class="notice">'+esc(t('noDossier'))+'</div>':facts.map(f=>factCard(f,state.tab==='sourceTab')).join('')));
}
function evaluation(s){let track=state.track==='all'?'all_U0':'E1_E2',ee=s.evaluation.filter(e=>e.track===track&&e.budget===state.budget);const first=ee[0];if(!first)return header(t('evaluation'),t('known'),s.study+' / '+s.target)+'<div class="notice">'+esc(state.lang==='zh'?'未提供适用评价标签；未计算命中数或回收率。':'Not evaluated — applicable labels were not provided. Hits and recall were not computed.')+'</div><div id="charts"></div>';return header(t('evaluation'),t('known'),s.study+' / '+s.target)+toolbar(s,true)+eligibilityGuide()+stats([[t('allPos'),first.all_positives,first.label_version],[t('measuredPos'),first.measured_positives,''],[t('eligiblePos'),first.eligible_positives,'']])+(Number(first.all_positives)===0?'<div class="notice warning">'+esc(t('noLabels'))+'</div>':'')+'<div class="panel flush"><div class="table-wrap"><table><thead><tr>'+['method','hits','qualifiedHits','recallAll','recallMeasured','recallEligible','capacity'].map(k=>'<th>'+esc(t(k))+'</th>').join('')+'</tr></thead><tbody>'+ee.map(e=>'<tr>'+[methodName(e.method),Number(e.all_positives)===0?'NA':n(e.hits),Number(e.all_positives)===0?'NA':n(e.qualified_hits),n(e.recall_all),n(e.recall_measured),n(e.recall_eligible),n(e.actual_budget)].map(v=>'<td>'+esc(v)+'</td>').join('')+'</tr>').join('')+'</tbody></table></div></div><div class="notice">'+esc(limitation(s))+'</div><div id="charts"></div>';}
function historyContent(ctx){if(!ctx.records.length)return '<div class="notice">'+esc(t('noContext'))+'</div>';const groups={};for(const r of ctx.records)(groups[r.task]??=[]).push(r);return '<div class="notice warning">'+esc(t('historyLimit'))+'</div>'+Object.entries(groups).map(([task,rr])=>'<details class="panel"><summary><strong>'+esc(taskLabel(task))+'</strong> · '+rr.length+' '+esc(t('rows'))+'</summary>'+rr.map(r=>'<article class="fact"><h3>'+esc(taskLabel(r.scenario))+' · '+esc(r.method)+'</h3>'+dl([[t('family'),r.cohort_family],[t('unit'),readable(r.statistical_unit)],[t('origin'),state.lang==='zh'?'研究报告值':'Reported analysis']])+'<p>'+esc(readable(r.claim_limit))+'</p>'+raw(JSON.parse(r.payload_json))+'<details><summary>'+esc(t('sourcePreview'))+'</summary><pre>'+esc(JSON.stringify(ctx.sources[r.row_id],null,2))+'</pre></details></article>').join('')+'</details>').join('');}
function sourcesContent(s){return header(t('sources'),t('sourceInfo'))+'<div class="panel">'+dl([[state.lang==='zh'?'评分软件':'Scoring software',meta.run.package_version],[state.lang==='zh'?'报告软件':'Report software',meta.report_package_version||meta.run.package_version],['Report schema',meta.report_schema],['Scientific schema',meta.run.schema_version],[t('universe'),s.universe],[t('ref'),s.reference],[t('origin'),meta.run.input_layer]])+'<div class="notice">'+esc(t('licence'))+'</div>'+raw(meta.run)+'</div><div class="panel"><h2>'+esc(t('material'))+'</h2><p><a href="sources/evidence_sources.json" download>Evidence sources (JSON)</a></p><p><a href="sources/history_records.json" download>Additional analyses (JSON)</a></p><p><a href="sources/history_sources.json" download>Sources for additional analyses (JSON)</a></p><p><a href="report.json">Report status</a> · <a href="assets/THIRD_PARTY.md">Resource terms / 资源声明</a> · <a href="assets/Project-LICENSE.txt">Code licence</a></p></div>';}
async function figures(s,seq){const cc=await load(s.figures_file,s.id+'|figures');if(seq!==renderSerial||state.scene!==s.id||state.view!=='evaluation'||!$('#charts'))return;$('#charts').innerHTML='<h2>'+esc(t('technical'))+'</h2><p class="muted">'+esc(t('technicalNote'))+'</p>'+cc.map(c=>'<details class="panel chart-card"><summary>'+esc(c.title)+'</summary><div class="chart-links"><a href="figures/'+c.id+'.svg" download>SVG</a><a href="figures/'+c.id+'.png" download>PNG</a><a href="figures/'+c.id+'.json" download>Data / source keys</a></div><button data-act="plot" data-value="'+esc(c.id)+'">'+esc(t('expand'))+'</button><div id="'+c.id+'" class="chart"></div></details>').join('');}
async function render(){
 const activeId=document.activeElement?.id,seq=++renderSerial;clearTimeout(searchTimer);$('#main').setAttribute('aria-busy','true');sidebar();$('#error').classList.add('hidden');
 try{
  const s=scene();if(!s){$('#main').innerHTML=home();$('#detail').classList.add('hidden');$('#workspace').classList.remove('has-detail');$('#main').setAttribute('aria-busy','false');return;}
  if(!s.methods.includes(state.method))state.method=(s.family==='PA1'||s.family==='LOCAL_source')?'source_D':'D1';
  const request={...state};const data=await load(s.method_files[request.method],s.id+'|'+request.method);if(seq!==renderSerial)return;
  const nextRows=expandData(data),nextEvidence=await load(s.evidence_file,s.id+'|evidence');if(seq!==renderSerial)return;
  const nextDomains={};if(request.method==='domain_Borda'){for(const m of [(s.family==='PA1'||s.family==='LOCAL_source')?'primary_only':'D_only','S_only','K_only']){const z=await load(s.method_files[m],s.id+'|'+m);if(seq!==renderSerial)return;nextDomains[m]=expandData(z);}}
  if(seq!==renderSerial)return;currentRows=nextRows;evidence=nextEvidence;domainRows=nextDomains;
  const html=state.view==='overview'?overview(s):state.view==='candidates'?candidates(s):state.view==='evaluation'?evaluation(s):state.view==='sources'?sourcesContent(s):state.view==='dossier'?'<div class="detail-full">'+link('← '+t('back'),'view','candidates')+detailContent(true)+'</div>':header(t('context'),t('history'))+'<div id="history">'+esc(t('load'))+'</div>';
  $('#main').innerHTML=html;if(state.view==='candidates'&&$('.table-wrap'))$('.table-wrap').scrollTop=listScroll;
  const show=!!state.gene&&state.view==='candidates';$('#detail').classList.toggle('hidden',!show);$('#workspace').classList.toggle('has-detail',show);if(show)$('#detail').innerHTML=detailContent();
  if(request.view==='evaluation')await figures(s,seq);
  if(request.view==='context'){const ctx=await load('data/history.js','history');if(seq===renderSerial&&state.scene===s.id&&state.view==='context'&&$('#history'))$('#history').innerHTML=historyContent(ctx);}
  if(seq===renderSerial){$('#main').setAttribute('aria-busy','false');if(activeId&&document.getElementById(activeId))document.getElementById(activeId).focus({preventScroll:true});}
 }catch(ex){if(seq===renderSerial)error(ex);}
}
function error(ex){$('#main').setAttribute('aria-busy','false');$('#error').textContent=ex.message||String(ex);$('#error').classList.remove('hidden');console.error(ex);}
document.addEventListener('click',async ev=>{const b=ev.target.closest('[data-act]');if(!b)return;let a=b.dataset.act,v=b.dataset.value;
 if(a==='scene')go({scene:v,view:'candidates',gene:'',method:'',q:'',page:0,boundary:false});
 if(a==='view')go({view:v});
 if(a==='budget')go({budget:v,page:0});
 if(a==='gene')go({gene:v,tab:'scoring'});
 if(a==='geneName'){const r=currentRows.find(r=>r.gene===v);if(r)go({gene:r.candidate_id,view:'candidates',tab:'scoring'});}
 if(a==='close')go({gene:'',view:'candidates'});
 if(a==='full')go({view:'dossier'});
 if(a==='tab')go({tab:v});
 if(a==='page')go({page:Number(v)});
 if(a==='sort')go({sort:v,desc:state.sort===v?!state.desc:false,page:0});
 if(a==='boundary')go({boundary:!state.boundary,page:0});
 if(a==='all')go({track:'all',boundary:false,page:0});
 if(a==='plot'){const plotSequence=renderSerial,plotScene=state.scene;try{if(!window.Plotly)await new Promise((resolve,reject)=>{let p=document.createElement('script');p.src='assets/plotly.min.js';p.onload=resolve;p.onerror=reject;document.head.appendChild(p);});if(plotSequence!==renderSerial||plotScene!==state.scene||state.view!=='evaluation'||!document.getElementById(v))return;const charts=window.CM_DATA[plotScene+'|figures'];const c=charts.find(c=>c.id===v);await Plotly.newPlot(v,c.traces,{barmode:'stack',margin:{l:120,r:20,t:30,b:65},paper_bgcolor:'#fff',plot_bgcolor:'#fff',font:{family:'Segoe UI, sans-serif',size:11},yaxis:{automargin:true},xaxis:{automargin:true},showlegend:true},{responsive:true,displaylogo:false,toImageButtonOptions:{format:'svg'},modeBarButtonsToRemove:['sendDataToCloud']});}catch(ex){if(plotSequence===renderSerial)error(ex);}}
});
let searchTimer;document.addEventListener('input',ev=>{if(ev.target.id==='search'){state.q=ev.target.value;state.page=0;listScroll=0;clearTimeout(searchTimer);const seq=renderSerial;searchTimer=setTimeout(()=>{const area=$('#candidate-area');if(seq!==renderSerial||state.view!=='candidates'||!area)return;area.innerHTML=candidateTable();const p=new URLSearchParams();for(const k of Object.keys(state))p.set(k,state[k]);history.replaceState(null,'','#'+p.toString());},100);}});
document.addEventListener('change',ev=>{if(ev.target.id==='method')go({method:ev.target.value,page:0});if(ev.target.id==='track')go({track:ev.target.value,page:0});});
$('#collapse').addEventListener('click',()=>document.body.classList.toggle('collapsed'));
$('#lang').addEventListener('click',()=>go({lang:state.lang==='en'?'zh':'en'}));
document.addEventListener('keydown',e=>{if(e.key==='Escape'&&state.gene)go({gene:'',view:'candidates'});});
window.addEventListener('hashchange',()=>{restore();render().catch(error);});
restore();render().catch(error);

