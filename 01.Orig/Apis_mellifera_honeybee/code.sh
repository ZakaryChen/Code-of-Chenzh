
cd ~/SIBE/data_download/Apis_mellifera_honeybee


URL="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE142044&format=file"
OUTPUT_FILE="GSE142044_files.tar"  # 通常GEO会返回一个tar文件

# 使用wget下载
# -c: 支持断点续传
# -L: 跟随重定向（很重要，NCBI经常使用重定向）
# -O: 指定输出文件名
# -v: 显示详细过程（可选）
wget -c -L -O ${OUTPUT_FILE} "${URL}"


if [ $? -eq 0 ]; then
    echo "下载成功！文件保存为：${OUTPUT_FILE}"
    echo "如需解压，可运行：tar -xf ${OUTPUT_FILE}"
else
    echo "下载失败，请检查网络或URL。"
fi

# 以下网站下载其他代码及信息
# https://figshare.com/articles/dataset/Single-cell_dissection_of_aggression_in_honeybee_colonies/16832518?file=31128184


