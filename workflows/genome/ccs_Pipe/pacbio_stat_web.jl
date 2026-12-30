
#-------------------------------------------
function count_char(str::String,base_CGN::AbstractArray)
	@inbounds for x in str
		if x == 'C'
			base_CGN[1] +=1
		elseif x == 'G'
			base_CGN[2] +=1 
		elseif x == 'N'
			base_CGN[3] +=1
		else
		end
	end
	nothing
end

#----------------------------------------
function process_fastq(file::String)
	regex_gz=r"\.gz$"
	regex_fq=r"(fq|fastq)$"
	if occursin(regex_gz,file)
		IN=open(`/PERSONALBIO/work/genome/g00/software/source/pigz-2.7/pigz -p 6 -d -c $file`,"r")
	else occursin(regex_fq,file)
		IN=open(file,"r")
	end
	
	line_num::Int64=0
	base_CGN=Int64[0,0,0]
	total_base::Int64=0
	array_len=Vector{Int32}([0])
	while !eof(IN)
		id::String = readline(IN)
		seq::String = readline(IN)
		plus::String = readline(IN)
		qual::String = readline(IN)
        len = length(seq)
		append!(array_len,len)
		count_char(seq,base_CGN)
	end
    popfirst!(array_len)
    total_base = sum(array_len)
    line_num = length(array_len)
	result = vcat(base_CGN,line_num,total_base)
	len_sorted = sort(array_len,rev=true)
	close(IN)
	return(result,len_sorted)
end

#----------------------------------------
function get_Nx0(arr::Vector{Int32},Nth::Int64)
	array_cumsum=cumsum(arr)
	Tvalue::Float32=(Nth*array_cumsum[end])/100
	len_sum=array_cumsum[end]
	for  (index,item) in enumerate(array_cumsum)
		if item > Tvalue
			return (index,arr[index])
            break   
		end
	end
end


#------------------main-------------------
file1=ARGS[1]
sample=ARGS[2]
type=ARGS[3]

(result,array_len)=process_fastq(file1)
(indexN20,len_N20)=get_Nx0(array_len,20)
(indexN50,len_N50)=get_Nx0(array_len,50)
(indexN90,len_N90)=get_Nx0(array_len,90)

GC_rate=(result[1]+result[2])*100/result[5]
N_rate=(result[3]*100)/result[5]
len_sum=sum(array_len)
count=length(filter(x->(x>1000),array_len))


#1C 2G 3N 4Q20 5Q30 6line_num 7total_base
OUT=open(sample*"."*type*".summary","w")
OUT2 = open(sample*"."*type*".stat","w")
OUT3 = open(sample*"."*type*".len","w")

println(OUT2,"#Sample\tTotal sequence number\tTotal sequence length\tMax\tMin\tN20\tN50\tN90\tN\tN_rate\tGC")
println(OUT2,sample,"\t",result[4],"\t",len_sum,"\t",array_len[1],"\t",array_len[end],"\t",len_N20,"\t",len_N50,"\t",len_N90,"\t",result[3],"\t",N_rate,"\t",GC_rate)



array_ascend = join(reverse(array_len),"\n")
println(OUT3,"length")
println(OUT3,array_ascend)

println(OUT,"Sample\t",sample)
println(OUT,"Min sequence length:\t",array_len[end])
println(OUT,"Max sequence length:\t",array_len[1])
println(OUT,"Total sequence number:\t",result[4])
println(OUT,"N20:\t",len_N20)
println(OUT,"N20 Number:\t",indexN20)
println(OUT,"N50:\t",len_N50)
println(OUT,"N50 Number:\t",indexN50)
println(OUT,"N90:\t",len_N90)
println(OUT,"N90 Number:\t",indexN90)
println(OUT,"N number:\t",result[3])
println(OUT,"N rate:\t",N_rate)
println(OUT,"Total sequence length:\t",len_sum)
println(OUT,"GC content %:\t",GC_rate)
println(OUT,"Sequences greater than 1kb:\t",count)

close(OUT)
