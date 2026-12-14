# In Advanced.jl, the tokenizer queues words and punctuation in reading order.
# The parser keeps the grammar symbols it still expects on a stack.

# ----------------------------------------------------------------------------
# Types
# ----------------------------------------------------------------------------

"""
    MyStack{T}

Keep the next grammar symbol at the end of the vector. Adding and removing
items at this end makes the last item added the first one removed. The type
parameter `T` specifies what the stack holds. The parser uses strings.

```julia
stack = MyStack{String}();
push!(stack, "NAME");
push!(stack, "GENE");
pop!(stack)               # "GENE" is checked first in "Gene A."
peek(stack)               # "NAME" is now the next expected symbol
```
"""
struct MyStack{T}
    items::Vector{T} # oldest symbol first, next symbol to process last
end

"""
    MyQueue{T}

Keep the next unread token at the front of the vector. Tokens are appended
at the back, so the first token added is the first one removed. For example,
the parser must read the word Gene before it can read the gene name A.

```julia
queue = MyQueue{MyToken}();
push!(queue, MyToken("GENE", "Gene"));
push!(queue, MyToken("NAME", "A"));
popfirst!(queue).text     # "Gene"
peek(queue).text          # "A" is still in the queue
```
"""
struct MyQueue{T}
    items::Vector{T} # next unread token first, most recently added token last
end

# ----------------------------------------------------------------------------
# Public constructors and methods
# ----------------------------------------------------------------------------

# The caller chooses T, the element type. T[] creates an empty vector of that type.
MyStack{T}() where {T} = MyStack{T}(T[])
MyQueue{T}() where {T} = MyQueue{T}(T[])

# Extending Base lets the parser use Julia's usual push!, peek and pop operations.

"""
    push!(stack::MyStack{T}, value::Any) -> MyStack{T}

Add the supplied value to the top of the stack and return the same stack.
The vector converts the value to its element type when a conversion exists.
"""
function Base.push!(stack::MyStack{T}, value::Any)::MyStack{T} where {T}

    push!(stack.items, value);
    return stack;
end

"""
    pop!(stack::MyStack{T}) -> T

Remove and return the item at the top. An empty stack raises an
`ArgumentError`.
"""
function Base.pop!(stack::MyStack{T})::T where {T}

    return pop!(stack.items);
end

"""
    peek(stack::MyStack{T}) -> T

Read the item at the top while keeping it in the stack. An empty
stack raises a `BoundsError`.
"""
function Base.peek(stack::MyStack{T})::T where {T}

    return last(stack.items);
end

"""
    isempty(stack::MyStack) -> Bool

Return true when the parser has no more grammar symbols to check.
"""
function Base.isempty(stack::MyStack)::Bool

    return isempty(stack.items);
end

"""
    length(stack::MyStack) -> Int

Count the symbols currently waiting on the stack.
"""
function Base.length(stack::MyStack)::Int

    return length(stack.items);
end

"""
    push!(queue::MyQueue{T}, value::Any) -> MyQueue{T}

Add the supplied value to the back of the queue and return the same queue.
The vector converts the value to its element type when a conversion exists.
"""
function Base.push!(queue::MyQueue{T}, value::Any)::MyQueue{T} where {T}

    push!(queue.items, value);
    return queue;
end

"""
    popfirst!(queue::MyQueue{T}) -> T

Remove and return the item at the front. An empty queue raises an
`ArgumentError`.
"""
function Base.popfirst!(queue::MyQueue{T})::T where {T}

    return popfirst!(queue.items);
end

"""
    peek(queue::MyQueue{T}) -> T

Read the item at the front while keeping it in the queue. An empty
queue raises a `BoundsError`.
"""
function Base.peek(queue::MyQueue{T})::T where {T}

    return first(queue.items);
end

"""
    isempty(queue::MyQueue) -> Bool

Return true when the parser has consumed every input token.
"""
function Base.isempty(queue::MyQueue)::Bool

    return isempty(queue.items);
end

"""
    length(queue::MyQueue) -> Int

Count the unread items currently in the queue.
"""
function Base.length(queue::MyQueue)::Int

    return length(queue.items);
end
