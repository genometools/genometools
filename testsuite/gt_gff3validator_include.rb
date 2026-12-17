# test OBO file parsing
obo_gff3_file="#{$testdata}standard_gene_as_tree.gff3"

Name "gt gff3validator valid file"
Keywords "gt_gff3validator"
Test do
  run_test "#{$bin}gt gff3validator #{obo_gff3_file}"
  grep last_stdout, "input is valid GFF3"
end

Name "gt gff3validator -typecheck sofa.obo"
Keywords "gt_gff3validator typecheck"
Test do
  run_test "#{$bin}gt gff3validator -typecheck sofa #{obo_gff3_file}"
  grep last_stdout, "input is valid GFF3"
end

Name "gt gff3validator -typecheck so.obo"
Keywords "gt_gff3validator typecheck"
Test do
  run_test "#{$bin}gt gff3validator -typecheck so #{obo_gff3_file}"
  grep last_stdout, "input is valid GFF3"
end

Name "gt gff3validator -typecheck so.obo (bug)"
Keywords "gt_gff3validator typecheck"
Test do
  run_test "#{$bin}gt gff3validator -typecheck so " +
           "#{$testdata}transient_edges_bug.gff3"
  grep last_stdout, "input is valid GFF3"
end

Name "gt gff3validator -typecheck so-xp.obo"
Keywords "gt_gff3validator typecheck"
Test do
  run_test "#{$bin}gt gff3validator -typecheck so-xp #{obo_gff3_file}"
  grep last_stdout, "input is valid GFF3"
end

Name "gt gff3validator remembers IDs across completed groups"
Keywords "gt_gff3validator"
Test do
  File.open("groups.gff3", "w") do |file|
    file.puts "##gff-version 3", "##sequence-region chr 1 100"
    file.puts "chr\t.\tgene\t1\t10\t.\t+\t.\tID=first", "###"
    file.puts "chr\t.\tgene\t11\t20\t.\t+\t.\tID=second", "###"
  end
  run_test "#{$bin}gt gff3validator groups.gff3 groups.gff3"
  File.open("groups.gff3", "a") do |file|
    file.puts "chr\t.\tgene\t21\t30\t.\t+\t.\tID=first"
  end
  run_test "#{$bin}gt gff3validator groups.gff3", :retval => 1
  grep last_stderr, "counterpart on line 3 by terminator ### on line 6"
end

Name "gt gff3validator rejects a completed parent after a current parent"
Keywords "gt_gff3validator"
Test do
  File.open("parents.gff3", "w") do |file|
    file.puts "##gff-version 3", "##sequence-region chr 1 100"
    file.puts "chr\t.\tgene\t1\t90\t.\t+\t.\tID=old", "###"
    file.puts "chr\t.\tgene\t1\t90\t.\t+\t.\tID=current"
    file.puts "chr\t.\texon\t1\t10\t.\t+\t.\tParent=current,old"
  end
  run_test "#{$bin}gt gff3validator parents.gff3", :retval => 1
  grep last_stderr, "corresponding Parent on line 3 by terminator ### on line 4"
end

Name "gt gff3validator corrupt file"
Keywords "gt_gff3validator"
Test do
  run_test("#{$bin}gt gff3 #{$testdata}corrupt.gff3", :retval => 1)
  grep last_stderr, "strand 'X'"
end
