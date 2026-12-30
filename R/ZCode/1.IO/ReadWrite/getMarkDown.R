#' @TODO 获取R markdown 输出
#' @param  input_Rmd, markdown文件路径，后缀为 *.Rmd
#' @param  outfile, 输出文件路径
#' @param  outType, 输出类型
#' @returnType
#' @return
#'
#' @author ZGX
getMarkDown <- function(input_Rmd=NULL, outfile=NULL, outType=c("doc.html", "doc.pdf", "ppt.pdf", "ppt.html")){
	library(rmarkdown)
	if(outType[1]=="doc.pdf")
		render(input=input_Rmd, output_file=outfile, output_format=pdf_document(latex_engine="xelatex", pandoc_args="--metadata=mainfont:SimSun", template="/pub5/xiaoyun/Bin/template.latex"), encoding="UTF-8")
	if(outType[1]=="ppt.pdf")
		render(input=input_Rmd, output_file=outfile, output_format=beamer_presentation(latex_engine="xelatex", pandoc_args="--metadata=mainfont:SimSun"), encoding="UTF-8")
	if(outType[1]=="doc.html")
	  render(input=input_Rmd, output_file=outfile, output_format="html_document", encoding="UTF-8")
	if(outType[1]=="ppt.html")
		render(input=input_Rmd, output_file=outfile, output_format=ioslides_presentation(logo="/pub5/xiaoyun/Bin/COM/logo_xteam.png", widescreen=TRUE, css="/pub5/xiaoyun/Bin/COM/xteam_ioslides.css"), encoding="UTF-8")
}

# The following output formats are available to use with R Markdown.
#
# Documents
# html_notebook - Interactive R Notebooks
# html_document - HTML document w/ Bootstrap CSS
# pdf_document - PDF document (via LaTeX template)
# word_document - Microsoft Word document (docx)
# odt_document - OpenDocument Text document
# rtf_document - Rich Text Format document
# md_document - Markdown document (various flavors)
# Presentations (slides)
# ioslides_presentation - HTML presentation with ioslides
# revealjs::revealjs_presentation - HTML presentation with reveal.js
# slidy_presentation - HTML presentation with W3C Slidy
# beamer_presentation - PDF presentation with LaTeX Beamer
# More
# flexdashboard::flex_dashboard - Interactive dashboards
# tufte::tufte_handout - PDF handouts in the style of Edward Tufte
# tufte::tufte_html - HTML handouts in the style of Edward Tufte
# tufte::tufte_book - PDF books in the style of Edward Tufte
# html_vignette - R package vignette (HTML)
# github_document - GitHub Flavored Markdown document
# You can also build books, websites, and interactive documents with R Markdown.
