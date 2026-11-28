# ------------------------------------------------------------------------------------------------ #
# StacksQueues.jl
#
# This file holds the course's teaching implementations of a stack and a queue. The `MyStack`
# type is last-in-first-out and the `MyQueue` type is first-in-first-out. Each type stores its
# items in an ordinary `Vector` held in a private `items` field. The CHEME 5800 text front end
# uses both types.
#
# Public types and functions:
#
#   MyStack{T}                 a LIFO stack that holds items of type T
#   MyQueue{T}                 a FIFO queue that holds items of type T
#   push!(stack, value)        adds value to the top of a stack
#   pop!(stack)                removes and returns the top item of a stack
#   push!(queue, value)        adds value to the back of a queue
#   popfirst!(queue)           removes and returns the front item of a queue
#   peek(stack) / peek(queue)  returns the next item to be removed, without removing it
#   isempty(...) / length(...) report whether a stack or queue is empty, and how many items it holds
# ------------------------------------------------------------------------------------------------ #

"""
    MyStack{T}

A last-in-first-out (LIFO) stack that holds items of type `T`. The item pushed most recently
is the first item removed. The stack stores its items in a `Vector{T}`, with the top of the
stack at the end of the vector.

Interact with a stack only through `push!`, `pop!`, `peek`, `isempty`, and `length`. The
`items` field is internal, private by convention, and may change without notice.

### Fields
- `items::Vector{T}`: the stored items, oldest first. The last entry is the top of the stack.

### Constructors
- `MyStack{T}()`: an empty stack that will hold items of type `T`.
- `MyStack{T}(items::Vector{T})`: a stack that starts with the given items; the last entry is
  the top.

### Example
```julia
stack = MyStack{Char}();   # an empty stack of characters
push!(stack, 'a');
push!(stack, 'b');
peek(stack)                # 'b', the item pushed last
pop!(stack)                # removes and returns 'b'
length(stack)              # 1
```
"""
struct MyStack{T}
    items::Vector{T} # the stored items; the last entry is the top of the stack
end

# The outer constructor MyStack{T}() makes an empty stack. The `where {T}` part says that T
# is a type parameter: the caller picks it, e.g., MyStack{Char}() makes a stack of characters -
MyStack{T}() where {T} = MyStack{T}(Vector{T}())

"""
    MyQueue{T}

A first-in-first-out (FIFO) queue that holds items of type `T`. The item pushed first is the
first item removed. The queue stores its items in a `Vector{T}`, with the front of the queue
at the start of the vector and the back at the end.

Interact with a queue only through `push!`, `popfirst!`, `peek`, `isempty`, and `length`. The
`items` field is internal, private by convention, and may change without notice.

### Fields
- `items::Vector{T}`: the stored items in arrival order. The first entry is the front of the
  queue.

### Constructors
- `MyQueue{T}()`: an empty queue that will hold items of type `T`.
- `MyQueue{T}(items::Vector{T})`: a queue that starts with the given items; the first entry is
  the front.

### Example
```julia
queue = MyQueue{Char}();   # an empty queue of characters
push!(queue, 'a');
push!(queue, 'b');
peek(queue)                # 'a', the item pushed first
popfirst!(queue)           # removes and returns 'a'
length(queue)              # 1
```
"""
struct MyQueue{T}
    items::Vector{T} # the stored items in arrival order; the first entry is the front of the queue
end

# The outer constructor MyQueue{T}() makes an empty queue of items of type T -
MyQueue{T}() where {T} = MyQueue{T}(Vector{T}())

# The public interface of each type is the set of Base functions extended below.
# No supported operation removes from the front of a `MyStack` or the back of a
# `MyQueue`. Julia does not hide fields, so `items` stays reachable; the interface
# marks it off-limits by convention, the way a leading underscore marks a helper.
#
# Each method below is a one-line function definition: `f(x) = expression` defines a
# function f whose body is that single expression. Writing `Base.push!(...)` adds a new
# method to Julia's own push! function, so push! also works on our types.

"""
    push!(stack::MyStack, value) -> MyStack

Add `value` to the top of `stack`. The stack is changed in place.

### Arguments
- `stack::MyStack`: the stack to add to.
- `value`: the item to add. Julia converts it to the stack's item type `T`, and throws an
  error if it cannot.

### Returns
- `MyStack`: the same stack, now holding `value` on top.
"""
Base.push!(stack::MyStack, value) = (push!(stack.items, value); stack) # (a; b) runs a, then b, and gives the value of b: we add value to the end of the vector, then return the stack

"""
    pop!(stack::MyStack) -> T

Remove the top item of `stack` and return it. The stack is changed in place.

### Arguments
- `stack::MyStack`: the stack to remove from.

### Returns
- `T`: the item that was on top, i.e., the item pushed most recently.

### Throws
- `ArgumentError`: the stack is empty.
"""
Base.pop!(stack::MyStack) = pop!(stack.items) # the top of the stack is the last entry of the vector

"""
    peek(stack::MyStack) -> T

Return the top item of `stack` without removing it.

### Arguments
- `stack::MyStack`: the stack to look at.

### Returns
- `T`: the item that `pop!` would remove next.

### Throws
- `BoundsError`: the stack is empty.
"""
Base.peek(stack::MyStack) = last(stack.items) # the last entry of the vector is the top of the stack

"""
    isempty(stack::MyStack) -> Bool

Return `true` when `stack` holds no items, and `false` otherwise.

### Arguments
- `stack::MyStack`: the stack to check.

### Returns
- `Bool`: `true` for an empty stack.
"""
Base.isempty(stack::MyStack) = isempty(stack.items)

"""
    length(stack::MyStack) -> Int

Return the number of items in `stack`.

### Arguments
- `stack::MyStack`: the stack to count.

### Returns
- `Int`: the number of items the stack holds.
"""
Base.length(stack::MyStack) = length(stack.items)

"""
    push!(queue::MyQueue, value) -> MyQueue

Add `value` to the back of `queue`. The queue is changed in place.

### Arguments
- `queue::MyQueue`: the queue to add to.
- `value`: the item to add. Julia converts it to the queue's item type `T`, and throws an
  error if it cannot.

### Returns
- `MyQueue`: the same queue, now holding `value` at the back.
"""
Base.push!(queue::MyQueue, value) = (push!(queue.items, value); queue) # (a; b) runs a, then b, and gives the value of b: we add value to the end of the vector, then return the queue

"""
    popfirst!(queue::MyQueue) -> T

Remove the front item of `queue` and return it. The queue is changed in place.

### Arguments
- `queue::MyQueue`: the queue to remove from.

### Returns
- `T`: the item at the front, i.e., the oldest item in the queue.

### Throws
- `ArgumentError`: the queue is empty.
"""
Base.popfirst!(queue::MyQueue) = popfirst!(queue.items) # the front of the queue is the first entry of the vector

"""
    peek(queue::MyQueue) -> T

Return the front item of `queue` without removing it.

### Arguments
- `queue::MyQueue`: the queue to look at.

### Returns
- `T`: the item that `popfirst!` would remove next.

### Throws
- `BoundsError`: the queue is empty.
"""
Base.peek(queue::MyQueue) = first(queue.items) # the first entry of the vector is the front of the queue

"""
    isempty(queue::MyQueue) -> Bool

Return `true` when `queue` holds no items, and `false` otherwise.

### Arguments
- `queue::MyQueue`: the queue to check.

### Returns
- `Bool`: `true` for an empty queue.
"""
Base.isempty(queue::MyQueue) = isempty(queue.items)

"""
    length(queue::MyQueue) -> Int

Return the number of items in `queue`.

### Arguments
- `queue::MyQueue`: the queue to count.

### Returns
- `Int`: the number of items the queue holds.
"""
Base.length(queue::MyQueue) = length(queue.items)
