#script
;
#	program for a computer written in linear algebra
# if anyone says optical computers can't run like a classical computer this
# program, when completed, will be proof to the contrary

1;
global word_size = 8;
global mem_size = 256;

#binary logic unit executor
# a - value a (1 x machine word)
# b - value b  (1 x machine word)
# op - BLU operation
# x - return value of operation
function x = blu_exec (a,b,op)
  global word_size;
#  disp(a)
#  disp(b)
  ab=a.*b;
  bm=([1;0;0;0]*a
    +[0;1;0;0]*b
    +[0;0;1;0]*ab
    +[0;0;0;1]*ones(1,word_size)
    )';
  x = bm * op';
endfunction
global op_zero = [0,0,0,0];
global op_one =  [0,0,0,1];
global op_and =  [0,0,1,0];
clear global op_or
global op_or  =  [1,1,-1,0];
global op_not_a = [-1,0,0,1];
global op_not_b = [0,-1,0,1];
clear global op_xor
global op_xor = [1,1,-2,0];
global op_xnor = [-1,-1,2,1];
global op_xor_not_a = [-1,-1,2,1];
clear global op_xor_not_b;
global op_xor_not_b = [-1,-1,2,1];
clear global op_and_not_a
global op_and_not_a = [0,1,-1,0];
clear global op_and_not_b
global op_and_not_b = [1,0,-1,0];
global op_nand = [0,0,-1,1];
global op_or_not_a = [-1,0,1,1];
global op_or_not_b = [0,-1,1,1];
global op_nor = [-1,-1,1,1];
global op_sel_a = [1,0,0,0];
global op_sel_b = [0,1,0,0];

%!test "blu_op_zero"
%!shared a, b
%!  a=[0,1,0,1];
%!  b=[0,0,1,1];
%!  global op_zero
%!  assert(blu_exec(a, b, op_zero), [0;0;0;0])
%!test "blu_op_one"
%!  global op_one
%!  assert(blu_exec(a, b, op_one), [1;1;1;1])
%!test "blu_op_and"
%!  global op_and
%!  assert(blu_exec(a, b, op_and), [0;0;0;1])
%!test "blu_op_or"
%!  global op_or
%!  assert(blu_exec(a, b, op_or), [0;1;1;1])
%!test "blu_op_not_a"
%!  global op_not_a
%!  assert(blu_exec(a, b, op_not_a), [1;0;1;0])
%!test "blu_op_not_b"
%!  global op_not_b
%!  assert(blu_exec(a, b, op_not_b), [1;1;0;0])
%!test "blu_op_xor"
%!  global op_xor
%!  assert(blu_exec(a, b, op_xor), [0;1;1;0])
%!test "blu_op_xnor"
%!  global op_xnor
%!  assert(blu_exec(a, b, op_xnor), [1;0;0;1])
%!test "blu_op_xor_not_a"
%!  global op_xor_not_a
%!  assert(blu_exec(a, b, op_xor_not_a), [1;0;0;1])
%!test "blu_op_xor_not_b"
%!  global op_xor_not_b
%!  assert(blu_exec(a, b, op_xor_not_b), [1;0;0;1])
%!test "blu_op_and_not_a"
%!  global op_and_not_a
%!  assert(blu_exec(a, b, op_and_not_a), [0;0;1;0])
%!test "blu_op_and_not_b"
%!  global op_and_not_b
%!  assert(blu_exec(a, b, op_and_not_b), [0;1;0;0])
%!test "blu_op_nand"
%!  global op_nand
%!  assert(blu_exec(a, b, op_nand), [1;1;1;0])
%!test "blu_op_or_not_a"
%!  global op_or_not_a
%!  assert(blu_exec(a, b, op_or_not_a), [1;0;1;1])
%!test "blu_op_or_not_b"
%!  global op_or_not_b
%!  assert(blu_exec(a, b, op_or_not_b), [1;1;0;1])
%!test "blu_op_nor"
%!  global op_nor
%!  assert(blu_exec(a, b, op_nor), [1;0;0;0])
%!test "blu_op_sel_a"
%!  global op_sel_a
%!  assert(blu_exec(a, b, op_sel_a), [0;1;0;1])
%!test "blu_op_sel_b"
%!  global op_sel_b
%!  assert(blu_exec(a, b, op_sel_b), [0;0;1;1])

global memory = rand(word_size, mem_size);
global mem_selector = eye(mem_size,1);
global shift_permutator = circshift(eye(mem_size),1);
function w = mem_get(address)
  global shift_permutator, global mem_selector, global memory;
  s = (mpower(shift_permutator, address)*mem_selector); #compute selection vector
  w = memory*s; #read value from memory matrix
endfunction

function mem_put(address, word)
  global shift_permutator, global mem_selector, global memory;
  s = (mpower(shift_permutator, address)*mem_selector); #compute selection vector
  word = word - memory*s; #modify to erase existing value
  mupdate = word * s'; #create update matrix
  memory = memory + mupdate;
endfunction

global pgm_size;
global program;
global pgm_selector = eye(pgm_size,1);
global pgm_shift_permutator = circshift(eye(pgm_size),1);
function w = pgm_mem_get(address)
  global pgm_shift_permutator, global pgm_selector, global program;
  s = (mpower(pgm_shift_permutator, address)*pgm_mem_selector); #compute selection vector
  w = program*s; #read value from memory matrix
endfunction

function pgm_mem_put(address, word)
  global pgm_shift_permutator, global pgm_mem_selector, global program;
  s = (mpower(pgm_shift_permutator, address)*pgm_mem_selector); #compute selection vector
  word = word - pgm*s; #modify to erase existing value
  mupdate = word * s'; #create update matrix
  memory = memory + mupdate;
endfunction

global ip; #instruction pointer
function i = fetch_instruction()
  global ip;
  i = pgm_mem_get(ip);
  ip++;
endfunction

function iwp = put_instruction(iwp, instruction)
  pgm_mem_put(iwp, instruction);
  iwp++;
endfunction

%!#test memory access - read
%!test
%!  global memory;
%!  assert(mem_get(0), memory(:,1))
%!  assert(mem_get(1), memory(:,2))
%!  assert(mem_get(3), memory(:,4))
%!  assert(mem_get(7), memory(:,8))
%!  assert(mem_get(15), memory(:,16))
%!test
%!  mem_put(0, [0;0;0;0;0;0;0;0]);
%!  assert(mem_get(0), [0;0;0;0;0;0;0;0]);
%!test
%!  mem_put(1, [1;0;0;0;0;0;0;0]);
%!  assert(mem_get(1), [1;0;0;0;0;0;0;0]);
%!test
%!  mem_put(2, [0;1;0;0;0;0;0;0]);
%!  assert(mem_get(2), [0;1;0;0;0;0;0;0]);
%!test
%!  mem_put(4, [0;0;1;0;0;0;0;0]);
%!  assert(mem_get(4), [0;0;1;0;0;0;0;0]);
%!test
%!  mem_put(8, [0;0;0;1;0;0;0;0]);
%!  assert(mem_get(8), [0;0;0;1;0;0;0;0]);

#encode/decode between bitvector and value representation
global encoder_vector = [1,2,4,8,16,32,64,128];
global xencoder_vector = [1,2,4,8,16,32,64,128,256];
global carry_bit = 256;
global decoder_matrix = eye(word_size) .* encoder_vector;
global decoder_matrix = eye(word_size) .* encoder_vector;
function x = bitvector_to_value(v)
  global encoder_vector;
  x = encoder_vector*v;
endfunction

function v = value_to_bitvector(x)
  global encoder_vector;
  global word_size;
  global decoder_matrix;
  sub_decode = bitand(x*ones(1,word_size),encoder_vector); #cheater step
  v = decoder_matrix \ sub_decode';
endfunction


function [v,c] = value_to_xbitvector(x)
  global encoder_vector;
  global word_size;
  global decoder_matrix, global carry_bit;
  c = x / carry_bit;
  sub_decode = bitand(x*ones(1,word_size+1),encoder_vector); #cheater step
  v = decoder_matrix \ sub_decode';
endfunction

assert(bitvector_to_value([0;0;1;0;0;1;1;1]), 0xE4);
assert(value_to_bitvector(0xE4), [0;0;1;0;0;1;1;1]);

#register matrix?

# fetch instruction
# ip 
# form address a
# a_sel
# a = reg|*(reg+offset)|immediate
# form address b
# b = reg|*(reg+offset)|immediate
# perform operation
# x = blu_exec(a, b, op)
# put result
# reg|*(reg+offset) = x
# update address
# 

global program;
function fetch_i()
  
endfunction

clear global carry;
global carry = zeros(word_size,1);
carry
#rotate right operation is adding the same value twice and adding the carry bit
#rotate left operation is word_size-shift operations
#right shift is adding the same value twice
#left shift is word_size-shift operations
function read_exec_update(op, muxop, address_a, address_b, address_x)
  global memory;
  global carry;
  global word_size;
  a = mem_get(address_a);
  b = mem_get(address_b);
  a_value = bitvector_to_value(a);
  b_value = bitvector_to_value(b);
  carry_op = muxop(3)*carry(1);
  display(a_value); display(b_value); display(carry_op);
  sum = a_value+(muxop(2))*(b_value+carry_op);
  display(sum);
  x = muxop(1)*blu_exec(a', b', op)
     +(1-muxop(1))*value_to_xbitvector(sum);
  #carry(1) = (1/0x100)*bitand(x(word_size+1),0x100) ; #track overflow/underflow
  #x += muxop(4)*carry; #carry early
  #carry -= muxop(4)*carry;
  mem_put(address_x, x);
endfunction
address_a = 5;
address_b = 7;
address_x = 11;
mem_put(address_a, [1;0;1;0;0;0;0;0]);
mem_put(address_b, [1;1;1;0;0;0;0;0]);
muxop = [1,0,0,0];
read_exec_update(op_xor, muxop, address_a, address_b, address_x);
assert(mem_get(address_x), [0;1;0;0;0;0;0;0]);

